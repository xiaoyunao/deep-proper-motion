"""Validate uncompressed delivery hashes and tabulate scientific figure facts."""
import gzip
import hashlib
import json
import numpy as np
from pathlib import Path
from deep_pm.closure_figures_v210 import S,OUT,read
from deep_pm.io import digest,read_summary,save_json

def wrap(k):
    p=S/('v210_'+k+'.json')
    if not p.exists():
        return gzip.decompress(p.with_suffix('.json.gz').read_bytes())
    return p.read_bytes()

def band_tables(rows):
    assert len(rows)==len({r["kind"] for r in rows})==11
    lines=["# 11 个仪器波段的系数与独立响应",
        "", "单位 mas/mag。数值为收缩后的系数 ± 条件夜间标准误，未包含全部参考架不确定度。训练支持依次是点源数、物理组数、独立单位数。SDSS 以 run、NSC 以台址夜为独立单位。APO r 的额外天顶项在约束模型中为零，静态项按相对基准定义为零。全自由 APO r 仅作诊断。所有系数均为试验值，生产不加这些项。",
        "", "| 仪器波段 | 源 / 组 / 单位 | 约束 DCR | 全自由 DCR | 联合 DCR | 星系 DCR |",
        "|---|---:|---:|---:|---:|---:|"]
    def fmt(r,key):
        value=r["estimates"].get(key)
        if value is None:
            assert r["kind"]=="APO/r"
            return "固定 0"
        return f"{value[0]:+.2f} ± {value[1]:.2f}"
    for r in rows:
        support=" / ".join(f"{r[k]:,}" for k in ["sources","groups","nights"])
        lines.append("| "+r["kind"]+" | "+support+" | "+" | ".join(
              fmt(r,m+"_dcr") for m in ["fixed","free","combined","galaxy"])+" |")
    lines.extend(["","## 联合候选的非天顶项","",
        "颜色为 APO r 的 r−i、其余 g−i。稳定亮度使用源级 r，单次偏离使用同源同仪器波段的相对星等。",
        "","| 仪器波段 | 颜色 E | 颜色 N | 稳定 E | 稳定 N | 单次 E | 单次 N |","|---|---:|---:|---:|---:|---:|---:|"])
    for r in rows:
        lines.append("| "+r["kind"]+" | "+" | ".join(fmt(r,"combined_"+t) for t in
            ["ce","cn","me","mn","be","bn"])+" |")
    lines.extend(["","## 跨源类的条件天顶斜率","",
        "每格给出有效源数和 C0 → 试验的残差斜率。用试验前后同一批测量。星系使用单独的同带模型，亮星相对于传播的 DR3，破折号表示无估计。不同源类不可作同源比较。",
        "","| 仪器波段 | 新 QSO | 留出星系 | DR3 亮星 |","|---|---:|---:|---:|"])
    lookup={(r["kind"],r["role"]):r for r in read("diagnostics")["trends"]}
    def trend(record):
        if record is None:
            return "—"
        f=record["coefficient"][record["fields"].index("predictor")]
        a,b=[f[record["outputs"].index(key)] for key in ("rawpar","newpar")]
        return f"{record['sources']:,} · {a:+.2f} → {b:+.2f}"
    for r in rows:
        lines.append("| "+r["kind"]+" | "+" | ".join(trend(lookup.get((r["kind"],role)))
                       for role in ["fresh","held","transfer"])+" |")
    lines.extend(["","[模型与完整协方差](../results/summary/v210_combined.json) · [收缩比例](../results/summary/v210_facts.json) · [斜率及其不确定度](../results/summary/v210_diagnostics.json) · [判定](experiment_A_v2.10_chromatic_closure.md)"])
    Path("reports/v210_band_tables.md").write_text(chr(10).join(lines)+chr(10))


def build():
    rel=read('release')
    hashes={**rel['dependencies'],'scope':rel['scope'],'decision':rel['decision']}
    assert rel['parent']==digest(S/'v29_release.json')
    assert rel['protocol']==digest(Path('docs/chromatic_protocol_v210.md'))
    for k,h in hashes.items():
        assert hashlib.sha256(wrap(k)).hexdigest()==h,k
    z=read('scope')['rows']
    assert sum(r['n'] for r in z)==rel['readback']['unique']
    assert sum(r['n'] for r in z if r['status']=='finite')==rel['readback']['finite']
    assert sum(r['n'] for r in read('exclusions')['rows'])==169218331
    assert sum(r['n'] for r in read('lineage')['rows'] if r['mode']=='nsc_only')==18841
    assert read('check')['selection']==hashes['decision']
    assert read('native')['check']==hashlib.sha256(wrap('check')).hexdigest()
    assert all(x['ng']>0 and len(x['boundary'])>0 for x in read('native')['local'])
    assert read('decision')['paired_pass'] is False
    d=read('decision')
    assert d['bias_gate'] and d['protections'] and not d['geometry']
    rows=[]
    for reg,mode,key in [('inside','joint_multi_epoch','xiao'),('inside','joint_multi_epoch','nsc'),('inside','joint','xiao'),('inside','all','xiao'),('inside','nsc_only','xiao'),
                         ('footprint','all','nsc'),('all','all','nsc')]:
        for r in read('pairs')['rows']:
            if r['mode']==mode and r['region']==reg and r['mag']>=21:
                a,b=r[key]['ours'],r[key][key]
                assert a['n']==b['n']
                rows.append(dict(region=reg,mode=mode,mag=r['mag'],compare=key,n=a['n'],
                    ours=a['radial_p68'],other=b['radial_p68'],gain_pct=100*(1-a['radial_p68']/b['radial_p68'])))
    tab=[]
    for h in read('models')['support']:
        k=h['kind']
        values={}
        for model in ['fixed','free','combined','galaxy']:
            fit=read(model)
            terms=fit.get('terms') or [[v,'dcr'] for v in fit['kinds']]
            err=np.sqrt(np.diag(fit.get('shrunk_covariance',fit.get('cov'))))
            for (b,t),a,se,p in zip(terms,fit['coefficient'],err,fit['pull']):
                if b==k:
                    values[model+'_'+t]=[a,se,p]
        tab.append(dict(**h,estimates=values))
    band_tables(tab)
    fig3=read_summary(S/'v28_held_residual_density.json')
    products={}
    for path in sorted(OUT.glob('*.png')):
        pdf=path.with_suffix('.pdf')
        assert pdf.read_bytes().startswith(b'%PDF') and path.read_bytes().startswith(b'\x89PNG')
        products[path.stem]=[digest(path),digest(pdf)]
    assert len(products)==15,len(products)
    out=dict(check_sha=digest(S/'v210_check.json'),native_sha=digest(S/'v210_native.json'),
         ledger_sha=digest(S/'v210_resource_final.json'),release=digest(S/'v210_release.json'),paired=rows,response=tab,
         response_units='mas/mag, damped night SE, shrinkage multiplier. APO static gauge and constrained DCR omitted.',
         previous_histogram=digest(S/'v28_held_residual_density.json'),fig3=[
          dict(kind=r['kind'],n=r['visits'],outside=r['visits']-r['plotted']) for r in fig3['rows']],
         public_panels_png_pdf=products)
    save_json(S/'v210_facts.json',out)
    print('Validated',len(hashes),'aggregates and',len(products),'pairs')

if __name__=='__main__':
    build()
