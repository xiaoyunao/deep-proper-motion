"""Recover a legacy increment at its original SHA, outside the old tree."""
import os
from pathlib import Path
import subprocess
import sys

from .io import digest
from .reference_visits_v26 import read


RESTORE = """
from pathlib import Path
import os
import sys
from deep_pm import incremental_catalogue_v26 as legacy

base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
file=Path(legacy.__file__)
old='folder=base/\"v2.6/incremental\"'
text=file.read_text()
if text.count(old)!=1:
    raise ValueError('The frozen restore kernel has a changed output path')
text=text.replace(old,'folder=base/\"v2.7/main-production/recovered-increment\"')
exec(compile(text,str(file),'exec'),legacy.__dict__)
legacy.one((base,int(sys.argv[1])))
"""


def restore_increment(base,path,expected,index):
    proof=read(path.with_suffix(".json"))
    if proof["sha256"]!=expected:
        raise ValueError("The original member receipt changed")
    restored=base/"v2.7/main-production/recovered-increment"/path.name
    if not restored.is_file():
        old=base/"v2.7/recover-v26-02fd971"
        package=old/"src/deep_pm"
        ticket=proof["ticket"]
        for field,filename in [("implementation","incremental_catalogue_v26.py"),
                               ("candidate","incremental_motion_v25.py"),("labels","selection_semantics.py")]:
            if digest(package/filename)!=ticket[field]:
                raise ValueError("Cannot reproduce the legacy candidate kernel of this origin")
        env=dict(os.environ,PYTHONPATH=str(old/"src")+os.pathsep+os.environ.get("PYTHONPATH",""))
        subprocess.run([sys.executable,"-c",RESTORE,str(index)],cwd=old,check=True,env=env)
    recovered=read(restored.with_suffix(".json"))
    if recovered!=proof or digest(restored)!=expected:
        raise ValueError("The restored historical members did not reproduce")
    return restored
