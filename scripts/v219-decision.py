"""Read de-identified paired summaries only. No recalibration or sample reselection."""
from pathlib import Path
import json
import numpy as np

base = Path("results/summary")
t = json.loads((base / "v219_terminal.json").read_text())
axes = t["all"]["groups"]
assert axes == ["origin","early","late"]
names = t["all"]["changes"][:6]
assert names == ["dabs_e","dabs_n","dP68_pct","dtail_pp","d1dev_e_pp","d1dev_n_pp"]
limits = [.30,.30,3.,.5,3.,3.]
assert t["all_pilots"]["samples"] == {} and t["all_pilots"]["held_all"]["n"] == 0
answer = dict(release="v2.12 J + W",decision="retain_J",scope="local_T_only",
              terminal_input=t["input"],limits=dict(zip(names,limits)),absolute_QSO=.30,
              groups=axes, strict_independent=0,components_T=[0],components_without_T=[1,2,3],
              spatial="identity_gain_not_confirmed_both_ends", JLT="historical_only",
              cluster="single_historical_field", differential="stop", checks={})
rows=[]
for stage in ("all","novel"):
    for name in ("QSO","held","HLC","GPS1+"):
        for mag in (["all"] if name=="held" else ["20","21","22","22a","22b","23"]):
            lookup=t[stage]
            a=lookup["held_all"] if name=="held" else lookup["samples"].get(name,{}).get(mag,{}).get("raw",{"n":0})
            k=f"{stage}/{name}/{mag}"
            row=answer["checks"][k]=dict(n=a["n"],groups=[a.get(x,0) for x in axes],
                                        effective=a.get("effective",{}),support=False)
            rows.append((k,a,row))
            if any("ci_"+g not in a for g in axes):
                continue
            bounds=np.array([a["ci_"+g]["JT"] for g in axes],dtype=float)[:,:,:6]
            levels=np.array([a["level_"+g] for g in axes],dtype=float)[:,:,:,:2]
            if not (np.isfinite(bounds).all() and np.isfinite(levels).all()):
                continue
            row.update(support=True,upper=bounds[:,1].max(0).tolist(),
                       lower=bounds[:,0].min(0).tolist(),intervals={},zero={})
            for i,m in enumerate("JT"):
                lo=levels[:,i,0].min(0)
                hi=levels[:,i,1].max(0)
                row["intervals"][m]=np.column_stack([lo,hi]).tolist()
                row["zero"][m]=bool((np.maximum(-lo,hi)<=.3).all()) if name=="QSO" else None
            row["unprotected"]=[n for n,u,l in zip(names,row["upper"],limits) if u>l]
            row["above_even_at_lower"]=[n for n,u,l in zip(names,row["lower"],limits) if u>l]
assert not answer['checks']['all/QSO/22']['zero']['T']
assert all(answer['checks'][f'all/QSO/{i}']['upper'][2]<0 for i in (21,22))
(base/"v219_decision.json").write_text(json.dumps(answer,indent=2,allow_nan=False)+"\n")

lines=[]
p=lines.append
def fmt(vals,d=3):
    return " / ".join(f"{v:.{d}f}" for v in vals)
def pair(a,metric,scale=1):
    return " → ".join(fmt(np.atleast_1d(a[m][metric])*scale) for m in "JT")
p("""# v2.19 终验配对与保护界限

[协议](../docs/protocol_v219.md) · [原始汇总](../results/summary/v219_terminal.json) · [裁决](../results/summary/v219_decision.json) · [空间与星团](v219_groups.md)

**J + W 定稿。** all 为未参与开发的身份，novel 为相对 v2.13–18 的整轨双端新子集，两者嵌套。再纳入 v2.9–12 先导组后双端新为零。全部 T 仅有分量 0。保留完整同源差分证据，不外推其他分量。观测 r，22a 和 22b 在 22.5 分开，23 止于 23.5。星系限合格时基，未按亮度裁切。东 / 北，单位 mas/yr，箭头 J → T。差模尾定义 >20。少于 10 个只报支持。

## 同源检验

|范围/样本/档|N|块 / 早 / 晚|两轴中位|逐源差中位|P68|尾 %|1σ %|
|---|---:|---:|---:|---:|---:|---:|---:|""")
for k,a,r in rows:
    if "J" in a:
        cells=[pair(a,"bias"),fmt(a["shift"]["JT"]),pair(a,"p68"),pair(a,"tail",100),pair(a,"c1",100)]
    else: cells=["—"]*5
    p("|"+"|".join([k,str(r["n"]),fmt(r["groups"],0),*cells])+"|")
p("""
## 三种配对重抽的最不利上界

每种 240 次，取三种 95% 上端最大值，负值表示三者上端均低于零。有效组数为各组占比平方和的倒数。绝对偏移变化先分别取中位再取绝对值。尾与覆盖距 68.27% 的变化单位为百分点。支持不足不判通过。

|样本|有效块 / 早 / 晚|绝对偏移变化上限|P68 变化 % 上限|尾增量上限|覆盖偏离增量上限|未保住的指标|
|---|---:|---:|---:|---:|---:|---|
|允许上限|各 ≥5 个实际组|0.30 / 0.30|3|0.5|3 / 3|—|""")
for k,a,r in rows:
    if not r["support"]:continue
    v=r["upper"]
    p(f"|{k}|{fmt([r['effective'][z] for z in axes],1)}|{fmt(v[:2])}|{v[2]:.3f}|{v[3]:.3f}|{fmt(v[4:])}|{', '.join(r['unprotected']) or '无'}|")
p("""
## QSO 绝对零点

各列写东、北两轴有符号 95% 区间。各组分别计算，要求全部位于 ±0.30。未通过包含区间过宽，不能一概解释为确定偏差。

|主档及分组|J 东|J 北|T 东|T 北|
|---|---:|---:|---:|---:|""")
for k,a,r in rows:
    if k.split("/")[1:] not in (["QSO","21"],["QSO","22"]):continue
    for g in axes:
        l=np.asarray(a["level_"+g])
        p("|"+k+"/"+g+"|"+"|".join(f"[{x:.3f}, {y:.3f}]" for i in (0,1) for x,y in l[i,:,:2].T)+"|")
p("""
## 外表星等与测量来源

未按差值削尾。每档依次列项目 r、外表 r、双方同档的 N 和北向差 J → T。原始汇总 external_mag.migration 以项目为行、外表为列，顺序为 <20、20、21、22、23、≥23.5、缺失。22b 单独按两种星等切分。""")
def north(a):
    return str(a["n"])+(f" ({a['J']['bias'][1]:+.3f} → {a['T']['bias'][1]:+.3f})" if "J" in a else "")
p("\n|外表/档|项目|外表|双方|\n|---|---:|---:|---:|")
for name in ("HLC","GPS1+"):
    e=t["all"]["external_mag"][name]
    for b in ("20","21","22","22a","22b","23"):
        a=t["all"]["samples"][name][b]["raw"]
        p(f"|{name}/{b}|{north(a)}|{north(e['raw'][b])}|{north(e['both'][b])}|")
p("\nGPS1+ 按归档输入标签拆分，同一档项目 r。标签不保证各位置绝对独立。\n\n|标签|21|22|22b|23|\n|---|---:|---:|---:|---:|")
for name,group in t["source"].items():
    p("|"+name+"|"+"|".join(north(group[x]) for x in ("21","22","22b","23"))+"|")
p("""
## 单组影响与查表

去掉单个来源块、代表扫描或末夜，取变化绝对值最大者。两轴中位按 J 东、J 北、T 东、T 北排列。后两列为相对 P68 变化与尾率差的变化，均已乘 100。各量的最坏组可能不同。""")
p("\n|样本|组|中位|P68|尾|\n|---|---|---:|---:|---:|")
for name,data in t['influence'].items():
    for b,z in data.items():
        for g,q in z['all'].items():
            v=q['max']
            p(f"|{name}/{b}|{g}|{fmt(v[:4])}|{v[4]*100:.3f}|{v[5]*100:.3f}|")
p("""
逐指标三组区间保留在原始汇总 all 或 novel → samples → 样本 → 档 → raw → ci_origin、ci_early、ci_late 的 JT。量序见 changes。level_* 按 J、T 记录两端与 levels 各量。外表同块亮暗、QSO 和留出星系差见 contrasts，误差与形态分层见 sensitivity。双端新单组影响见 influence 的 both。""")
Path("reports/v219_terminal.md").write_text("\n".join(lines)+"\n")
