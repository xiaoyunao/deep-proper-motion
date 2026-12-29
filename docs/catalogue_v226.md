# v2.26 · 完整 T 的研究表

在 NERSC 已分配的计算节点，用项目环境和本仓库 src 读取。入口相对本项目 PScratch 根目录为 `v2.26/solution.json`，同级 `solution.sha256` 及 73 个依赖摘要。只读查询不需要重新建网。当前查询层只覆盖已拟合的物理身份，不能用覆盖格面积估算完整性。正式 J 仍从 [v2.23](catalogue_v223.md) 查询。

```sh
export PYTHONPATH="$PSCRATCH/deep-proper-motion/v2.26/run/src:${PYTHONPATH:-}"
python - <<'PY'
from pathlib import Path
import os, json
import numpy as np
from deep_pm.catalogue_v226 import Research, mean_covariance
d=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.26'
s=Research(d/'solution.json')
a=s.query(bounds=(358,2,-90,90))
print(a.shape, a.status.value_counts())
p=a.physical_id.iloc[0]
print(s.query(physical_id=p)[['ra','dec','pmra','pmdec','baseline','runs','nights']])
print(s.members(p)[['survey','group','observation_time','weight','e','n']].head())
PY
```

RA、Dec 用度，矩形左闭右开，可过零。上述跨零度查询命中 3443 行。每次进程首次接触分区核摘要。未处理身份或空范围返回单行 not_processed，不补 J。上游无解仍在 v2.23 带原因，未被选来拟合 T 的来源要到母表区分无解和未抽。签发的有限样本没有拟合失败。processed 表示有局部支持，partial 表示部分访次回退，no_local 表示全退。旧库没有相同的支持计数，按回接到的实际非零位移判断，不能推断原角点数量。角色、历史与新增互斥，老组的 key_id 修订状态须回查母表。

## 坐标、依赖与分组

- `ra,dec` 为 J2015.5 ICRS 度。E,N 是原地基自行，pmra、pmdec 为采用值，东向已含 cos δ，单位 mas/yr。唯一附加量为零，控制诊断 z 只存在元数据；不要再次加它的方差。短时线性传播用局部位移矩阵的两行 [1,Δt,0,0] 和 [0,0,1,Δt] 左右乘协方差。未拟合视差。
- cov 为行优先 4×4，顺序局部东向位置、东向自行、北向位置、北向自行。位置扰动用 mas。parts 按早期原生、晚期原生、两端底噪、同步网与系数、测光排列。H 存在成员 h0…h7，按 4×2 展开。response 为居中 48×4 带符号公共响应，存为单精度；用 47 作分母。photo 为有符号两列测光响应。原图、系数与局部共同项已在同一扰动中，禁止逐项再加。形式误差以固定成员、终权和参考解为条件，未包含未知的场系统差或外参。
- member_sha 绑定排序后的检测键，成员表保存 group、kind、观测时刻、原误差、T 位移和 48 次响应的标准差。新片完整扰动由相应分量的 keys、nodes 经球面搬运恢复，历史见 v2.17/19 原片和 v2.25 角色及观测表。保留上述依赖、两代入口、v2.12 图和发布输入。星团与对照的 use 由索引 role 表示。旧 passes 与新支持、dominant（组杠杆 >0.8，仅提示）、group_warning、error_available 分开。不得用验收结果重选成员。

## 有符号群体均值

下面接上例。对同一批地基结果，先按物理身份合并重复权重。普通场由固定顺序取得，不按运动挑选。成员少的场只能演示条件误差，真实星族自身的分散另计。

```python
import pandas as pd
def batch(t):
    res=[]
    for k,g in t.groupby('part'):
        table=pd.read_parquet(s.bound(s.meta['files'][k]['ground']))
        res.append(g[['physical_id']].merge(table,on='physical_id',validate='one_to_one'))
    return pd.concat(res).set_index('physical_id').loc[t.physical_id].reset_index()
def show(g,w):
    independent,shared=mean_covariance(g,w)
    print(w@g[['E','N']].values, np.sqrt(np.diag(independent+shared)))
info=json.loads((d/'example_stars22.json').read_text())
i=s.index
g=batch(i[(i.stage=='stars')&(i.origin==info['name'])&(i.r>=22)&(i.r<23)])
show(g,np.ones(len(g))/len(g))
c=i[i.role=='cluster']
g=batch(c)
p=pd.read_parquet(d.parent/'v2.23/private_cluster_check.parquet').set_index('physical_id').loc[g.physical_id]
w=np.zeros((2,len(g)))
for j in range(8):
    u=(p.on & p.stratum.eq(j)).to_numpy()
    dark=p.faint.to_numpy()
    masks=[u & ~dark,u & dark]
    n=min(m.sum() for m in masks)
    if n:
        for a,m in enumerate(masks): w[a,m]=n/m.sum()
w/=w.sum(1)[:,None]
for a in [w[0],w[1],w[1]-w[0]]:show(g,a)
```

示例普通场 9 人，标准误 1.715 / 1.774。星团八层亮暗差条件标准误 0.342 / 0.353。旁场扣除时按有效面积比给旁场负权，再分别归一。不能把公共项除以人数。不同参考分量不应当作同一个物理场。
