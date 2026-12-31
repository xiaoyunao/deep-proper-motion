"""Non-overlapping supplemental reads inside the same active parent job. Only fresh outputs."""
import subprocess,os,sys
from pathlib import Path
v=Path(os.environ['v']);b=v.parent
if 'check' in sys.argv: os.environ['DR16Q']
def run(file,*args):
 if (v/file).exists():return
 print('read',file,flush=True)
 rc=subprocess.call([sys.executable,'-Bu',*map(str,args)])
 print('end',file,rc,flush=True)
 if rc:failed.append(file)
failed=[]
if 'prep' in sys.argv:
 run('gps1_inputs.json','v228_gps.py','--dir',v/'stellar','--root',b,'--out',v/'gps1_inputs.json')
 run('disk/nersc_archive.json','v228_volumes.py','remote',v/'disk')
if 'V3' in sys.argv:
 run('v3-audit.json','v228_raw.py','scan')
if 'check' in sys.argv:
 run('raw.json','v228_raw.py','score')
 run('motion.json','v228_motion.py')
 run('north.json','v228_north.py','--root',b,'--qso-dir',v/'census','--dr16q',os.environ['DR16Q'],'--workers','4','--out',v/'north.json')
if failed:raise SystemExit(str(failed))
