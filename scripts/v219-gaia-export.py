"""Public export only. Do not copy the unfenced private summary into Git."""
import argparse
import hashlib
import json
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def public(data):
    """Preserve paired primary claims, remove unsupported strata and single extrema."""
    for tag in ('fresh','extra'):
        if 'position' not in data[tag]:
            continue
        for key,sub in data[tag]['position']['by_kind'].items():
            if sub['n']<10:
                sub.pop('radial_p68',None)
        item=data[tag]['pm']['injection']
        item['absolute_difference']=item['absolute_difference'][:3]
        item['absolute_difference_quantiles']=[50,68,95]
    for k,b in data['historic'].items():
        for c,x in b['contrasts'].items():
            for cam,sub in x['by_camera'].items():
                if sub['pairs']<10 or sub['n']<5:
                    x['by_camera'][cam]=dict(n=sub['n'],pairs=sub['pairs'])
    return data


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('input',type=Path)
    parser.add_argument('--output',type=Path,default=Path('results/summary/v219_gaia.json'))
    args=parser.parse_args()
    raw=json.loads(args.input.read_text())
    if 'export' not in raw:
        raw['export']=dict(private_aggregate_sha=digest(args.input),script_sha=digest(Path(__file__)),
            suppression='Within-band N<10 or camera pairs<10 or camera origins<5: counts only. '
                        'No single injection extremes.')
    args.output.write_text(json.dumps(public(raw),indent=2,ensure_ascii=False,allow_nan=False)+'\n')
