"""Checkpoint-aware final readout after a signed training decision."""
import os,sys
from pathlib import Path
from .io import read_summary,digest,save_json

def finalize(b):
    from . import chromatic_endpoints_v29,chromatic_decision_v29,chromatic_pilot_v29,chromatic_motion_v29
    root=b/'v2.9'
    if not (root/'paired.json').exists():
        chromatic_pilot_v29.run(b,42,'final')
    if not (root/'pm_endpoint.json').exists():
        chromatic_endpoints_v29.run(b)
    if not (root/'decision.json').exists():
        chromatic_decision_v29.run(b)
    if read_summary(root/'decision.json')['adopted']=='C0':
        chromatic_motion_v29.price(b)

def readback(b):
    from . import motion_science_v28
    top=b/'v2.9/adopted'
    motion_science_v28.run(top,24)

def recovery(b):
    from . import motion_examples_v28,motion_truth_v28
    top=b/'v2.9/adopted'
    motion_truth_v28.run(top)
    motion_examples_v28.run(top)

def deliver(b):
    from . import chromatic_verify_v29,motion_delivery_v28
    root=b/'v2.9'
    top=root/'adopted'
    out=top/'v2.8/adoption'
    science=out/'science'
    if not (science/'external.json').exists():
        chromatic_verify_v29.external(b,out)
    chromatic_verify_v29.motion(b,out)
    motion_delivery_v28.run(top)
    doc=read_summary(out/'release.json')
    doc.update(version='v2.9',query='deep_pm.chromatic_stage_v29.open_master',
           decision=digest(root/'decision.json'),predecessor=digest(b/'v2.8/adoption/release.json'),
           native_opportunities=digest(science/'native.json'),external_errors=digest(science/'external.json'))
    save_json(root/'release.json',doc)

def open_master(base):
    from .motion_master_v28 import open_master as query
    root=Path(base)/'v2.9'
    note=read_summary(root/'release.json')
    if note['decision']!=digest(root/'decision.json') or note['amendment_database']!=read_summary(
          root/'adopted/v2.8/adoption/release.json')['amendment_database']:
        raise ValueError('Different adopted release')
    return query(root/'adopted')

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    root=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    {'final':finalize,'readback':readback,'recovery':recovery,'deliver':deliver}[sys.argv[1]](root)
