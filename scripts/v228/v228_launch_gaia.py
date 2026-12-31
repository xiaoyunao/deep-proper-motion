import os,sys,subprocess
from pathlib import Path
v=Path(os.environ['v'])
p=Path(__file__).resolve().with_name('v228_gaia.py')
for extra in ([],['--verify']):
 subprocess.run([sys.executable,'-Bu',p,'--out',v/'gaia','--workers','7',*extra],cwd=v.parent/'v2.27/run',check=True)
