# 怎样使用正式 J 的自行及误差

**优先以实际联合多历元作为单星分析的起点。** 先看 [正式样本定义、完整查询和选择漏斗](v219_selection.md)，再读 [条件覆盖表](v219_science_tables.md)。主表查询在已分配的计算节点执行。按登记分片读取时保留继承 owner，定位按签发位置及 scan_zone。不要把示例分片看成随机抽样。

## 最小选择

在上述查询打开的 master 视图上，按下式选主区、实际联合多历元和已知观测 r。取消最后一个条件即可保留未知 r。完整性研究要另保留无解母表。实际查询优先用已有签名分片，避免为小范围查数扫描全表。

```sql
SELECT count(*) AS n
FROM master
WHERE main_joint AND status='finite' AND mode='joint_multi_epoch'
  AND r IS NOT NULL AND r < 23.5
```

## 复用现成结果

以下两个 Python 示例只读公开汇总，从仓库根目录顺序运行。

```python
import json, numpy as np
from pathlib import Path

def read(name):
    return json.loads(Path(f"results/summary/v219_{name}.json").read_text())

a = read("errors_new")
print(a["pm"]["QSO"]["21"]["rates"])
for key, row in a["cells"]["QSO"].items():
    if key.startswith("21|single|"):
        print(key, row["n"], row["groups"]["origin"]["g"], row["rates"])
```

dev、new、fresh、extra 分别对应 v2.15 至 v2.18 四套局部足迹。每批单列，不根据批次中位数猜全域分位数。完整表中的主区联合 270,734,256 条，限制多历元后 262,680,024 条。普通六块实际抽查的已知 r 联合入口为 91,280，依次加入形态、竞争、训练身份、时基和两轴误差后留 19,525。后者适合探索性较洁净恒星研究，显著偏向明亮、孤立、多历元源。运动修订的 5,000 条探针是另一个抽样框，不能拿它估整体占比。

- W 给定成员、模型和末轮稳健权重。保留正式 4×4 协方差（局部东位置、东自行、北位置、北自行），自行子阵取 0 起下标 1、3，非对角元素也要用。坐标历元 J2015.5。未知星等自行可以用，跨目录配对须留意星等口径、历元传播及竞争身份。无解与零自行区分。
- 在 new 足迹中，21–22 等 QSO 东、北轴 1σ 实测 71.41%、69.92%，超过 3σ 分别 0.80%、0.96%。同一高斯尺度无法同时给出偏宽的中心和偏厚的尾部。不能因中心略宽就下调所有误差。QSO 验证的是已被识别的静止目标。Gaia DR3 亮星只用于一致性，外表差含配对与外表误差，HLC 的大差值不能全归给 J。
- 极短时基、运动修订、形态、邻源、角色和测量次数是科学选择条件。密集场、非点状与颜色缺失样本应另做同条件控制。未知 r 不填作暗档。若同场静止源不足，报告均值的条件误差并单列绝对零点未认证。

## 星团和星流

目标集合须独立于待测自行，先定光度、旁场、掩膜和权重，再评估污染。以下为 EN 已平行移动至同一基底的运算，C 是每源自行边际，D 是同一生产分量的同步参考与响应偏移，形状分别为 (N,2,2) 和 (N,48,2)。只有正式 4×4 边际时无法还原跨源协方差，须回到版本相同的参考解和测量影响矩阵。独立参考分量按各自的共同项传播。

```python
def group_cov(C, D, w):
    w = np.asarray(w)
    u = D - D.mean(axis=1, keepdims=True)
    local = C - np.einsum("nsi,nsj->nij",u,u)/(D.shape[1]-1)
    independent = np.einsum("n,nij->ij", w*w, local)
    common = np.cov(np.einsum("n,nsi->si", w, u).T)
    return independent + common

g = read("groups_new")["apertures"]["Q21"]["circle_0.210_10"]
for i, mode in enumerate(["J","L","T"]):
    predicted = np.hypot(g["independent"][i],g["common"][i])
    assert np.isclose(predicted,g["conditional"][i])
    print(mode,predicted,g["rms"][i])
```

new 的 20 个场、每场 10 颗 QSO、0.21° 半径，J 的独立项二维 RMS 2.4445、同步项 0.0610，平方相加开根得 2.4453 mas/yr。实测未减均值的场平均模 RMS 为 3.2500。两者之差不能当作每个方向固定偏移，也不能直接平方相加二次计入共同误差。若要构造经验加项，应在其他足迹按几何和人数匹配，估计均值外积减已传播协方差的平均值，仅保留正特征方向，并核对训练外覆盖。本次未推荐普适加项。

平均用和为 1 的权重，沿流两段之差用一组和为 +1、另一组和为 −1 的权重。两段同时做矩阵运算。内部差可以抵消平移，不能用它证明绝对零点准确。20 和 50 kpc 处 1 mas/yr 分别相当于 94.8 和 237.0 km/s。成员内禀运动、视向运动导致的透视、差异消光及污染另计。[实测孔径与 NGC 5466](v219_groups.md)。
