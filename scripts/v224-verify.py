"""Offline check of the signed aggregate handoff. Does not run any fits."""
import hashlib
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'results/summary'
F = ROOT / 'figures/v224'
MANIFEST = D / 'v224_manifest.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((D / f'v224_{name}.json').read_text())


def check():
    assert __debug__
    audit = read('audit')
    plan = read('plan')
    for key in ('release', 'J'):
        assert audit[key] == plan[key]
    assert audit['examples']['rows'] == 19 and audit['partitions'] == 33
    assert audit['prediction_fold2']['qso'] == 97970
    assert audit['reproduction']['cells'] == 611
    for name, sig in audit['files'].items():
        assert sha(D / ('v224_' + name)) == sig, name
    ledger = read('ledger')
    assert ledger['open'] == 0 and ledger['gpu']['charged'] == 0
    jobs = ledger['allocations']
    assert all(j['pool'] == 'cpu' and j['state'] in ('COMPLETED', 'FAILED') for j in jobs)
    assert {j['phase'] for j in jobs} == {j['phase'] for j in jobs if j['state'] == 'COMPLETED'}
    charge = sum(j['seconds'] * j['units'] for j in jobs) / (256 * 3600)
    assert math.isclose(charge, ledger['cpu']['charged']) and charge <= .60
    assert ledger['regular_remaining'] >= 2
    assert math.isclose(ledger['regular_remaining'] + charge, 4.98275390625)
    data = read('evaluate')
    for k, n in [('all21', 121162), ('all22', 72399), ('hq21', 62297), ('hq22', 8097)]:
        s = data['samples'][k]
        assert s['n'] == n and s['local'] <= s['supported'] <= n
        v = s['spatial']
        index = v['order'].index('z')
        assert math.isclose(1 - v['point'][index] / v['point'][0],
                            v['point'][len(v['order']) + index], abs_tol=1e-8)
    assert data['samples']['all22']['gates']['z']['gain'] < .10
    for tag in ['selection', 'cluster', 'validation', 'physics']:
        physics = tag == 'physics'
        receipt = read(tag + ('_figure' if physics else '_figures'))
        inputs = {receipt['input']: receipt['sha256']} if physics else receipt['inputs']
        for name, sig in inputs.items():
            assert sha(D / name) == sig, name
        for name, sig in receipt.get('outputs', {}).items():
            assert sha(F / name) == sig, name
        code = ROOT / f'scripts/v224-{tag}-figures.py'
        assert sha(code) in (receipt.get('code'), receipt.get('script'), receipt.get('source')), tag
    figs = list(F.glob('*.png'))
    assert len(figs) == 14 and {p.name[:2] for p in figs} == {f'0{i}' for i in range(1, 7)}
    for p in figs:
        assert p.read_bytes().startswith(b'\x89PNG')
        assert p.with_suffix('.pdf').read_bytes().startswith(b'%PDF')
    for doc in list((ROOT / 'reports').glob('v224*.md')) + [
            ROOT / 'reports/experiment_A_v2.24_zero_point.md', ROOT / 'docs/progress_v224.md',
            ROOT / 'docs/protocol_v224.md']:
        for link in re.findall(r'\]\(([^)]+)\)', doc.read_text()):
            if '://' not in link:
                assert (doc.parent / link.split('#')[0]).is_file(), (doc.name, link)
    receipt = json.loads(MANIFEST.read_text())
    for key, sig in receipt['sha256'].items():
        assert sha(ROOT / key) == sig, key
    print(f"Verified {len(receipt['sha256'])} files, {len(figs)} plot pairs, "
          f"{len(audit['files'])} Slurm summaries, {len(jobs)} allocations.")


if __name__ == '__main__':
    check()
