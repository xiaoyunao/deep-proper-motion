"""Recover a legacy increment at its original SHA, outside the old tree."""
import os
from pathlib import Path
import subprocess
import sys

from .io import digest
from .reference_visits_v26 import read


RESTORE = """
import inspect
from pathlib import Path
import os
import sys
from deep_pm import incremental_catalogue_v26 as legacy

base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
task=(base,int(sys.argv[1]))
destination=base/'v2.7/main-production/recovered-increment'
if 'output' in inspect.signature(legacy.one).parameters:
    legacy.one(task,output=destination)
else:
    file=Path(legacy.__file__)
    old='folder=base/\"v2.6/incremental\"'
    text=file.read_text()
    if text.count(old)!=1:
        raise ValueError('The frozen restore kernel has a changed output path')
    text=text.replace(old,'folder=base/\"v2.7/main-production/recovered-increment\"')
    exec(compile(text,str(file),'exec'),legacy.__dict__)
    legacy.one(task)
"""
IMPLEMENTATIONS={
    "c5f28b85026eec19a0c6311bc2e29a176879b6cc87efad2f596920a15f6606a4":"02fd971",
    "2939ccc3c099afe28327536a5474eeedfde7c6eed8901d8732402c43c0fa2c8b":"7b91de7",
}


def restore_increment(base,path,expected,index):
    proof=read(path.with_suffix(".json"))
    if proof["sha256"]!=expected:
        raise ValueError("The original member receipt changed")
    restored=base/"v2.7/main-production/recovered-increment"/path.name
    if not restored.is_file():
        ticket=proof["ticket"]
        release=IMPLEMENTATIONS.get(ticket["implementation"])
        if not release:
            raise ValueError("Unknown legacy candidate implementation")
        old=base/"v2.7"/f"recover-v26-{release}"
        package=old/"src/deep_pm"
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
