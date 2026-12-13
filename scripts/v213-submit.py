"""Invoke from a staged code snapshot in scratch. No production entry point."""
import os
from pathlib import Path
import runpy
import argparse

def main():
    cli=argparse.ArgumentParser()
    stages=dict(inventory=8,data=18,phot=18,model=22,static=14,frames=33,compare=24,score=16,control=13)
    cli.add_argument('stage',choices=stages)
    a=cli.parse_args()
    root=Path(__file__).resolve().parents[1]
    w=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.13'
    markers={'inventory':'private_selection.json','data':'private_truth.parquet','model':'model.json',
             'frames':'refined.json','static':'static.json','control':'control.json','score':'position.json'}
    if a.stage in markers and (w/markers[a.stage]).exists():
        raise SystemExit('Completed product present. Inspect signatures before any replacement.')
    submit=runpy.run_path(str(root/'scripts/v25-submit.py'))['submit']
    submit(w,108,350,stages[a.stage],a.stage,[str(root/'scripts/v27-worker.sh'),str(root),
           'stellar_'+a.stage+'_v213'],False,[],budget=3,reserve=.12,prefix='dpm213',
           qos='regular',required_free=(500,150000))
if __name__=='__main__':main()
