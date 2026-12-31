"""The compute image lacks the GPFS quota binary. Query the exact affected Lustre user quota."""
import os,sys
import clean
def local_quota():
 out=clean.call('lfs','quota','-u',os.environ['USER'],os.environ['PSCRATCH'])
 assert 'kbytes' in out and 'files' in out and '21474836480' in out
 return out
if __name__=='__main__':
 assert sys.argv[1]=='apply' and not (clean.d/'before').exists() and not (clean.d/'removed').exists()
 clean.quota=local_quota
 clean.apply()
