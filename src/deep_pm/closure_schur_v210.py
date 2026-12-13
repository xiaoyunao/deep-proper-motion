"""Batched exact 2x2 Schur operator and reference chromatic derivatives."""
import numpy as np
from numba import njit,prange
from . import full_reference_solver as native
from .ordered_reference_product import group_rows

@njit(parallel=True,cache=True)
def shifts(ptr,g,sky,jac,zen,col):
    out=np.zeros((len(g),2))
    for s in prange(len(col)):
        if not np.isfinite(col[s]):
            continue
        for j in range(ptr[s],ptr[s+1]):
            h=g[j]
            c=0.
            e=0.
            n=0.
            for u in range(3):
                c+=zen[h,u]*sky[s,0,u]
                e+=zen[h,u]*sky[s,1,u]
                n+=zen[h,u]*sky[s,2,u]
            if c>.2:
                for a in range(2):
                    out[j,a]=(jac[s,a,0]*e+jac[s,a,1]*n)*(col[s]-.7)/c
    return out

@njit(parallel=True,cache=True)
def adjacency(ptr,g,off,src,perm):
    size=np.zeros(len(perm),np.int64)
    for block in prange(min(512,len(perm))):
        mark=np.full(len(perm),-1,np.int32)
        for j in range(block,len(perm),min(512,len(perm))):
            k=perm[j]
            count=0
            for p in range(off[k],off[k+1]):
                s=src[p]
                for t in range(ptr[s],ptr[s+1]):
                    y=g[t]
                    if mark[y]!=k:
                        mark[y]=k
                        count+=1
            size[k]=count
    return size

@njit(parallel=True,cache=True)
def assemble(ptr,g,w,inv,off,obs,src,perm,ind,delta,band,nb):
    cols=np.empty(ind[-1],np.int32)
    mat=np.zeros((ind[-1],4))
    rhs=np.zeros((len(perm),2,nb))
    for block in prange(min(512,len(perm))):
        seen=np.full(len(perm),-1,np.int64)
        for j in range(block,len(perm),min(512,len(perm))):
            k=perm[j]
            ii=ind[k]
            cols[ii]=k
            seen[k]=ii
            last=ii+1
            for p in range(off[k],off[k+1]):
                s=src[p]
                i=obs[p]
                a,b,c=w[i]
                u,v,z=inv[s]
                x=a*u+b*v
                y=a*v+b*z
                l=b*u+c*v
                m=b*v+c*z
                mat[ii,0]+=a
                mat[ii,1]+=b
                mat[ii,2]+=b
                mat[ii,3]+=c
                h=band[k]
                if h>=0:
                    rhs[k,0,h]+=a*delta[i,0]+b*delta[i,1]
                    rhs[k,1,h]+=b*delta[i,0]+c*delta[i,1]
                for t in range(ptr[s],ptr[s+1]):
                    dest=g[t]
                    q=seen[dest]
                    if q<ii or q>=last:
                        q=last
                        last+=1
                        seen[dest]=q
                        cols[q]=dest
                    aa,bb,cc=w[t]
                    xx=x*aa+y*bb
                    xy=x*bb+y*cc
                    yx=l*aa+m*bb
                    yy=l*bb+m*cc
                    mat[q,0]-=xx
                    mat[q,1]-=xy
                    mat[q,2]-=yx
                    mat[q,3]-=yy
                    h=band[dest]
                    if h>=0:
                        rhs[k,0,h]-=xx*delta[t,0]+xy*delta[t,1]
                        rhs[k,1,h]-=yx*delta[t,0]+yy*delta[t,1]
    return cols,mat,rhs

@njit(parallel=True,cache=True)
def apply(ind,cols,mat,z):
    ans=np.zeros_like(z)
    for k in prange(len(z)):
        for i in range(ind[k],ind[k+1]):
            h=cols[i]
            for j in range(z.shape[2]):
                ans[k,0,j]+=mat[i,0]*z[h,0,j]+mat[i,1]*z[h,1,j]
                ans[k,1,j]+=mat[i,2]*z[h,0,j]+mat[i,3]*z[h,1,j]
    return ans

def solve(ind,cols,mat,rhs,tol=2.e-9):
    """Pin the same last group as the native solver. Return ungauged responses."""
    m=mat[ind[:-1]].reshape(-1,2,2)
    inv=np.linalg.inv(m)
    inv[-1]=0.
    r=rhs.copy()
    r[-1]=0.
    v=inv@r
    p=v.copy()
    x=np.zeros_like(r)
    dot=lambda a,b:np.einsum('ijk,ijk->k',a,b)
    init=np.sqrt(dot(r,r)).clip(1.e-25)
    rho=dot(r,v)
    for i in range(4000):
        ap=apply(ind,cols,mat,p)
        ap[-1]=0.
        denom=dot(p,ap)
        alpha=np.divide(rho,denom,out=np.zeros_like(rho),where=denom>1.e-40)
        x+=p*alpha
        r-=ap*alpha
        err=np.sqrt(dot(r,r))/init
        if i%100==0: print('normal residual',i,err.max(),flush=True)
        if err.max()<tol:break
        v=inv@r
        nxt=dot(r,v)
        p=v+p*np.divide(nxt,rho,out=np.zeros_like(nxt),where=rho>1.e-40)
        p[:,:,err<tol]=0.
        rho=nxt
    check=apply(ind,cols,mat,x)-rhs
    check[-1]=0
    error=np.sqrt(dot(check,check))/init
    if not np.isfinite(error).all() or error.max()>1.e-7:
        raise ValueError(('Schur residual',error))
    return x,error

def response(ptr,g,prec,weight,delta,band,nb):
    ng=len(band)
    w,ai,_=native.prepare(ptr,g,prec,delta,weight,ng)
    off,obs,src=group_rows(ptr,g,ng)
    perm=np.random.default_rng(210).permutation(ng)
    count=adjacency(ptr,g,off,src,perm)
    print('adjacency',count.sum(),flush=True)
    ind=np.r_[0,count.cumsum()]
    cols,mat,rhs=assemble(ptr,g,w,ai,off,obs,src,perm,ind,delta,band,nb)
    print('assembled',flush=True)
    probe=np.random.default_rng(210).normal(size=(ng,2))
    v=native.schur_product(ptr,g,w,ai,np.ones(len(ptr)-1),probe,ng)
    comp=apply(ind,cols,mat,probe[:,:,None])[:,:,0]
    discrepancy=np.linalg.norm(v-comp)/np.linalg.norm(v)
    if discrepancy>1.e-9:raise ValueError('Product mismatch')
    return solve(ind,cols,mat,rhs),discrepancy

def regauge(point,change,nsc):
    y=point-change
    return y-np.median(y[nsc],axis=0)
