"""Execute one locked prospective test with restartable phase signatures."""
from pathlib import Path
import os
from . import closure_pilot_v210,closure_diagnostics_v210,closure_decision_v210,closure_panels_v210
from .io import digest,read_summary

def run(b):
    w=b/'v2.10'
    for mod,name in [(closure_pilot_v210,'paired'),(closure_diagnostics_v210,'diagnostics'),
                     (closure_decision_v210,'decision'),(closure_panels_v210,'panels')]:
        file=w/(name+'.json')
        if not file.exists():
            print('running',name,flush=True)
            mod.run(b)
        meta=read_summary(file)
        if name in ['paired','diagnostics']:
            assert digest(w/'selection.json')==meta['selection']
        if name=='paired':
            assert digest(w/'private_result.parquet')==meta['sha']
        if name=='decision':
            assert digest(w/'diagnostics.json')==meta['diagnostic']
        print('sealed',name,digest(file),flush=True)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
