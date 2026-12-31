"""Bounded personal project inventory only. Preserve historical entries."""
from pathlib import Path
import os,sys,json,time,hashlib
from deep_pm.accept_inventory_v223 import inventory
v=Path(os.environ['v'])
area=Path(os.environ['DPM_ARCHIVE']).resolve()
for tag,root in (('scratch',v.parent),('home',Path.home().resolve()/'projects/deep-proper-motion'),('archive',area)):
 out=v/('inventory_'+tag)
 if (out/'inventory.json').exists() and tag!='archive':continue
 if out.exists():out=v/(out.name+os.environ['SLURM_JOB_ID'])
 out.mkdir(exist_ok=False)
 inventory(root,out,12 if tag=='scratch' else 3)
