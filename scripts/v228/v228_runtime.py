"""Cold launcher. Isolate the signed reader and its exact archived pyarrow runtime."""
from pathlib import Path
import sys,os,hashlib,json,runpy
assert sys.flags.isolated and sys.flags.dont_write_bytecode and __debug__
kit=Path(__file__).resolve().parents[1]
assert kit.name=='recovery-8e67c0a' and Path(sys.argv[1]).resolve()==kit.parent
def gate(event,args):
 if event=='open' and isinstance(args[0],(str,bytes)):
  p=Path(os.fsdecode(args[0])).resolve()
  if str(p).startswith('/pscratch/') or ('deep-proper-motion' in p.parts and kit.parent not in p.parents):
   raise RuntimeError('unarchived dependency')
sys.addaudithook(gate)
rt=kit/'runtime'
files=json.loads((kit/'pyarrow.json').read_bytes())
for rel,expected in files.items():
 p=kit/rel
 assert kit in p.parents and p.resolve()==p
 assert hashlib.sha256(p.read_bytes()).hexdigest()==expected
sys.path.insert(0,str(rt))
import pyarrow
assert pyarrow.__version__=='17.0.0' and rt in Path(pyarrow.__file__).resolve().parents
runpy.run_path(str(kit/'tests/cold.py'),run_name='__main__')
