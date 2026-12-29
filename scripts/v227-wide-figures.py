"""Rebuild the five full-footprint science plates from public evidence."""
import argparse
import gzip
import json
import os
from pathlib import Path
import sys

os.environ['SOURCE_DATE_EPOCH'] = '1798588800'
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from deep_pm import qfig_v227, widesky_v227


def render(outdir, summary=ROOT/'results/summary'):
    def read(tag):
        path = summary/f'v227_{tag}.json'
        if path.is_file():
            return json.loads(path.read_bytes())
        with gzip.open(path.with_suffix('.json.gz'), 'rt') as stream:
            return json.load(stream)
    area, history, q, g = map(read, ('area', 'history', 'score', 'groups'))
    if not (area['signature'] == g['release'] == q['release']):
        raise ValueError('plot inputs refer to different releases')
    if not (area['totals']['n'] == q['n'] == q['solved'] == 262_680_024):
        raise ValueError('incomplete full-footprint readout')
    if len(g['production']['domain']['cells']) != 58:
        raise ValueError('unexpected stellar-field demonstration')
    widesky_v227.draw(area, dict(g, fields=q['fields']), outdir, summary)
    qfig_v227.draw(q, history, outdir)
    for name in ('01_footprint', '02_runs', '03_coverage', '04_zero', '05_groups'):
        for ext in ('png', 'pdf'):
            if not (outdir/f'{name}.{ext}').stat().st_size:
                raise ValueError('empty output '+name)
    print('Rendered 5 PDF/PNG pairs for', q['release'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('outdir', type=Path, nargs='?', default=ROOT/'figures/v227')
    parser.add_argument('--summary', type=Path, default=ROOT/'results/summary')
    args = parser.parse_args()
    render(args.outdir, args.summary)
