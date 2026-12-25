"""Apply the same Schur operator without forming exposure pairs in dense scans."""
import ctypes as ct
import os
import subprocess
import tempfile
import numpy as np
from scipy.sparse.linalg import LinearOperator, cg
import inspect

# Reproducible CSR row order. OpenMP only distributes independent rows.
SOURCE=r"""
extern "C" void multiply(int n,const int* p,const int* i,const double* v,
                         const double* x,double* y,int workers) {
    #pragma omp parallel for num_threads(workers) schedule(dynamic,64)
    for(int k=0;k<n;k++) {
        double s=0;
        for(int j=p[k];j<p[k+1];j++) s+=v[j]*x[i[j]];
        y[k]=s;
    }
}
"""
def compile_local():
    # Compile only inside the allocation and load a private binary.
    assert os.environ.get('SLURM_JOB_ID')
    with tempfile.TemporaryDirectory(dir=os.environ.get('SLURM_SUBMIT_DIR')) as t:
        path=t+'/schur.so'
        subprocess.run(['/usr/bin/g++','-O3','-ffp-contract=off','-fopenmp','-fPIC','-shared','-x','c++','-','-o',path],input=SOURCE,text=True,check=True)
        f=ct.CDLL(path).multiply
        f.argtypes=[ct.c_int]+[ct.c_void_p]*5+[ct.c_int]
        f.restype=None
        return f
def csr(m,kernel):
    if not kernel:return m.dot
    assert m.format=='csr' and m.indices.dtype==np.int32 and m.indptr.dtype==np.int32
    assert m.data.dtype==np.float64
    args=(m.shape[0],m.indptr.ctypes.data,m.indices.ctypes.data,m.data.ctypes.data)
    def apply(x):
        x=np.ascontiguousarray(x,dtype=np.float64)
        y=np.empty(m.shape[0],dtype=np.float64)
        kernel(*args,x.ctypes.data,y.ctypes.data,int(os.getenv('DPM_CG_THREADS','24')))
        return y
    return apply
def factor(N,blocks,free,kernel):
    pairs=[(csr(h.T.tocsr(),kernel),csr(t,kernel)) for _,_,_,_,_,h,t,_ in blocks]
    diag=N.diagonal()[free]
    assert np.all(diag>0)
    n=len(free)
    def mv(x):
        v=np.zeros(N.shape[0])
        v[free]=x
        s=N@v
        for h,t in pairs:s-=t(h(v))
        return s[free]
    mat=LinearOperator((n,n),matvec=mv,dtype=float)
    pre=LinearOperator((n,n),matvec=lambda a:a/diag,dtype=float)
    tol={'rtol':1.e-10} if 'rtol' in inspect.signature(cg).parameters else {'tol':1.e-10}
    def apply(b):
        x=np.zeros_like(b)
        for z,out in zip(b.reshape(len(b),-1).T,x.reshape(len(x),-1).T):
            rhs=z[free]
            u,code=cg(mat,rhs,M=pre,atol=1.e-14,maxiter=1200,**tol)
            err=np.linalg.norm(mv(u)-rhs)/max(1.e-8,np.linalg.norm(rhs))
            if code or err>1e-8:raise ArithmeticError((code,err))
            out[free]=u
        return x
    return apply
