"""Replay the Xiao PM_SOURCE accounting correction from saved aggregate evidence.

No FITS rows read here. The complement is identifiable only when the independent
full scan exhausts the labels and the stellar script has an exact DESI gate.
"""
import argparse
import hashlib
import json
from pathlib import Path


def need(cond, msg):
    if not cond:
        raise ValueError(msg)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_counts(local, full, scan):
    labels=full['all_PM_SOURCE']
    need(set(labels)=={'DESI','Gaia'} and all(type(v) is int and v>0 for v in labels.values()),
         'Unknown or missing V3 source label. Do not infer local Gaia count.')
    need(sum(labels.values())==full['V3']==scan['rows']==local['rows'],'row count mismatch')
    need(full['fits_bytes']==scan['bytes']==46955050560,'unexpected Xiao V3 size')
    need(labels['DESI']==scan['DESI'],'independent DESI count mismatch')
    need(0<=local['desi']<=labels['DESI'] and 0<=local['local']-local['desi']<=labels['Gaia'],
         'inconsistent candidate scope')
    need(full['ground']+full['gaia_omitted']==full['within30'],'independent Gaia neighbourhood accounting')
    need(local['gaia']==0 and not any(v.startswith('GAIA') for v in labels),
         'case-sensitive counter not reproducible')
    need(scan['non_DESI_links']==0,'unexpected Xiao spectroscopy crossmatch')
    return {'full':labels, 'candidate_rows':local['local'], 'candidate_DESI':local['desi'],
            'candidate_Gaia_by_complement':local['local']-local['desi'],
            'candidate_literal_GAIA_prefix':local['gaia'], 'row_reassignment':0,
            'basis':'Only DESI and Gaia occur. The local diagnostic tests the GAIA prefix case-sensitively. '
                    'The exact DESI comparison, independent of this diagnostic, supplies every science row.'}


def audit(directory):
    directory=Path(directory)
    scripts=Path(__file__).resolve().parent
    xref=directory/'v3-audit.json'
    if not xref.is_file():
        xref=directory/'raw.json'
    gs=directory/'v228_groups.json'
    ga=directory/'gaia'/'gaia.json'
    x,groups,gaia=[json.loads(p.read_bytes()) for p in [xref,gs,ga]]
    starcode=scripts/'v228_stars.py'
    gaiacode=scripts/'v228_gaia.py'
    # Archived run receipts preserve executable hashes. Public path substitutions
    # can change file hashes, so check the label predicates in the distributed code.
    need('full=np.char.strip(h["PM_SOURCE"].astype("U10"))' in gaiacode.read_text()
         and 'extra,ns=np.unique(full[~desi],return_counts=True)' in gaiacode.read_text(),
         'unexpected V3 label scan')
    need(gaia['release']==groups['baseline_T'],'inconsistent T release')
    need("np.char.startswith(source,'GAIA')" in starcode.read_text()
         and "ii=ii[source=='DESI']" in starcode.read_text(),'unexpected source gate')
    spot=groups['readback']['raw_xiao']
    need(spot['source_unique']>0 and spot['exact_old_pm'],'stellar check absent')
    result=check_counts(groups['Xiao'],gaia['inputs']['Xiao'],x)
    result['stellar_raw_spot']=spot['source_unique']
    result['Xiao_sha256']=x['data']
    result['receipt_code_sha256']={starcode.name:groups['code'],gaiacode.name:gaia['generation']}
    result['local_code_sha256']={p.name:sha(p) for p in (starcode,gaiacode)}
    result['evidence_sha256']={p.name:sha(p) for p in (gs,ga,xref)}
    return result


def explain(directory):
    d=audit(directory)
    return (f'**来源标签复核。** [全表原标签计数](../results/summary/v228/gaia/gaia.json)中，'
            f'`PM_SOURCE` 仅有 `DESI` {d["full"]["DESI"]:,} 行和 `Gaia` {d["full"]["Gaia"]:,} 行。'
            f'原始汇总 `v228_groups.json` 的 `Xiao.gaia={d["candidate_literal_GAIA_prefix"]}` '
            '只统计区分大小写的 `GAIA` 前缀，漏计了 `Gaia`。'
            f'因此粗筛窗内有 {d["candidate_rows"]:,} − {d["candidate_DESI"]:,} = '
            f'{d["candidate_Gaia_by_complement"]:,} 行 `Gaia`，由两类标签穷尽全表推得。'
            '这是候选窗内的原始行数，不能用作唯一匹配的恒星数。'
            'X 地基行一直由独立条件 `PM_SOURCE == "DESI"` 选入。'
            '该计数问题不改变样本、配对或统计，保留原始回执。'
            '[重放核对](../scripts/v228/v228_labelcheck.py)可在仓库根目录执行 '
            '`python3 scripts/v228/v228_labelcheck.py`。')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--summary',type=Path,default=Path('results/summary/v228'))
    print(json.dumps(audit(parser.parse_args().summary),indent=2,sort_keys=True,allow_nan=False))
