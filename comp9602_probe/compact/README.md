# 异质表计下的共用线路鲁棒探测

调节一组住户，用本组和组外的电表读数估计一条共用线的增益。输入 `U` 和读数权重 `W` 在未知噪声情景揭晓前一起决定。每行对应一条侧支，每列为一轮。不同住户有不同的调节平方单价。每个方案都使用一单位总预算，单轮没有固定费用。

## 最短运行路径

Python 3.10 或以上。解压后在脚本所在目录运行，无须 Topo 仓库或外部数据。

```bash
python -m pip install -r requirements.txt
python allocation.py
```

[allocation.py](allocation.py) 是通用入口。下例给出 32 块组内表、8 块参考表的首个打乱增量算例，以及两种自定义输入。`Experiment` 的输入是**方差**。

```python
from allocation import Experiment, optimize
from many import instance
from screen import screen
from strategies import fold, two_group_bound

anonymous = Experiment([2, 2, 1, 1], [1, 1, 9, 9])
identified = Experiment([1, 3, 2], [2, 1, 4], n=2, extra=[3, 7, 1], count=1)
case = instance(32, 8, 96020, "shuffled")
plan, info = optimize(case)
pair, single, menu, mean = screen(case)
two = fold(plan, case.price)
for p in (mean, pair, single, menu, plan, two):
    print(p.method, p.U.shape[1], case.risk(p.W, average=True), case.risk(p.W))
print(info["lower"], info["upper"], info["gap"])
print(two_group_bound([1, 1, 9, 9]))       # (1.606887..., 0.04043278...)
print(two_group_bound([4.7, 4.9, 5.1, 5.3]))  # 相同交点，峰值 0.1479035...
```

- `price` 为正单价向量，`n` 为单位方差参考表数。未给 `extra` 时，`base` 是一张仅知数值的匿名清单，对手可以任意重排。提供 `extra` 时，`base` 和 `extra` 逐表对应。最多 `count` 块表增加相应方差。最坏情景跨轮保持一致。
- `plan.U` 和 `plan.W` 可直接使用。读数 `Y` 为减去当轮组外参考均值后的归一化平方电压降。估计量为 `(plan.W * Y).sum()`。若成本预算改为 `B`，输入乘以 `sqrt(B)`，读数权重除以同一数，方差除以 `B`。
- `optimize` 先解每块表一个二阶锥的放松。横向长度能闭合就重建读数，再按正交投影重算输入。用修复后的乘子给出下界，按实际矩阵计算上界。若相对间隙超过 `1e-6`，由 [conic.py](conic.py) 解完整半定规划并再次检查。`exact_fallback=False` 可只返回锥下界、可行试验和实测间隙。此时须看间隙再判断精度。
- [screen.py](screen.py) 比较两套固定方向、单轮前缀、增强候选集和平均方案。前缀内的权重已经对最坏增量优化。增强候选集还试若干种相对行长，并对方向做一维优化。该基准本身也需要计算。若平均下界不可达，返回可行的平均前缀作对照。
- [strategies.py](strategies.py) 提供固定方向 B、C 和两轮构造。`two_group_bound(v, n)` 对等人数、两档价格、每组至少两行的任意正方差清单，返回交点和跨全部单价比的最大剩余节省。交点为 `inf` 时返回极限。`fold` 用完整设计的方向构造两轮方案，不能作为独立基准。
- [robust.py](robust.py) 保留小算例直接解。它的 `design(sd, price, n, mode)` 输入是**标准差**。`mode` 可取 `"known"`、`"mean"`、`"robust"`。`protect` 最小化平均与最坏方差的加权和。[examples.py](examples.py) 的 `capped(2.0)` 给出十户平均方差上限为 2 的特定构造。

## 复现实验和图件

```bash
python robust.py
python checks.py
python many.py
python evidence.py
python figures.py
```

[checks.py](checks.py) 核查 144 组直接构造和额外的界与反例。[many.py](many.py) 生成 240 个受控输入的[逐例记录](results/many.csv)与[分组摘要](results/summary.csv)。组内表数为 16、32、64、128，参考表数为 1 或组内数的四分之一，每个组合使用种子 96020 至 96029。价格沿 1 到 9 的等比网格设置，基础值和另一组数值分别取网格的独立排列。[evidence.py](evidence.py) 导出[交点曲线](results/patterns.csv)和[首个 32 表打乱算例的全部输入与读数矩阵](results/exposure.csv)。

[figures.py](figures.py) 用 Matplotlib 生成十幅矢量 PDF、文字可编辑 SVG 和 600 dpi PNG，保存在 `figures/`。已有上述 CSV 时，直接运行 `python figures.py` 即可重画。若更改了算例，先运行 `many.py` 和 `evidence.py` 更新 CSV。

| 图名 | 读图时要区分的量 |
|---|---|
| `feeders`、`geometry` | 六户和十户的组内侧支、参考表、读数投影与横向闭合 |
| `frontier`、`limits` | 平均和最坏风险折中、已知标签的单轮界、未知标签的保护代价 |
| `costs`、`patterns` | 沿用同价方向的损失、在两套方向中择优后的剩余节省 |
| `study`、`exposure` | 增强候选集的剩余空间、锥迭代数、32 表预算与最坏八项 |
| `protection`、`convergence` | 保护的平均代价、折回两轮后的余量、小算例二分间隙 |

## 怎样解释收益

`R` 是最坏方差。`A` 是所有排列或大小为 `count` 的子集均匀时的平均方差。均值是比较口径，未从实测频率拟合。对照风险为 `S`，联合方案最坏方差为 `U`，有效下界为 `L`。已实现的节省为 `1-U/S`，最多可节省 `1-L/S`。平均代价用返回方案的平均方差除以最小平均方差再减一。最小平均方差部分仅有上下界，取各端点的中位数，表中按两位小数显示。

| 每类 80 例 | 相对 B、C 择优的中位节省 | 相对增强候选集 | 平均代价中位数范围 | 仅凭锥下界即可确认候选集余量不超过 5% |
|---|---:|---:|---:|---:|
| 匿名清单 `list` | 4.72% | 0.22% | 7.42%–7.43% | 80 |
| 同比增量 `aligned` | 38.20% | 2.14% | 7.48%–7.68% | 76 |
| 打乱增量 `shuffled` | 29.24% | 2.80% | 9.13%–9.19% | 67 |

`saved_*`、`paid_*`、`protected_*`、`third_upper`、`folded_vs_menu` 列都已乘 100。`paid_*` 衡量所付的平均代价，`protected_*` 比较两种目标的最优值。`gap` 和 `relative_gap` 是相对数，前者对应求解器恢复的方案，后者允许在舍入误差下选择更好的候选。`folded` 为两轮可行值，`third_upper` 用下界核算第三轮最多还能省多少。不会把找到的可行值当成最佳两轮。

- 十户价格比 1.1 时，最坏方差比平均最优方案低 34.89%，比 B 仅低 0.17%。价格比 2 时，比 B 低 8.30%，比 B、C 中较好者低 0.820%。价格比 4 时，后者仅剩 0.0011%。
- 两档等人数且 `k/(n μ)=0.8` 时，清单不同可让峰值从约 4.0433% 变到 17.1573%。前者要求较大一半的均值达到门槛。不能将 4.04% 当作任意精度或价格的严格上界。
- 单价 `(2,2,2,1)` 与清单 `(1,1,9,9)` 的第三轮严格必要。两组可行方向分别给出低于 0.713% 和 0.627% 的节省上界。三表反例的第三轮收益超过 1/101。240 组大输入的两轮可行方案给出的最大剩余空间低于 0.189%，只是这批输入的数值结果。

## 可选复核与报告

在完整复现包中运行上述命令后，再执行

```bash
python -m pip install -r audit/requirements.txt
python -m audit.general
python -m audit.verify
python -m audit.heterogeneous
python -m audit.export
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error notes/main.tex
```

- [英文稿](report/main.tex) 为 IEEE 双栏 10 pt 共 5 页。[中文推导](notes/main.tex) 26 页，快速阅读第 1–3、14–18、19–24 页。第 25、26 页为完整半定规划、核验和预算换算。图和排版数值来自 [figures.py](figures.py) 及 [audit/export.py](audit/export.py)。
- [符号核查](audit/general.py) 验证关键恒等式、取等实例与反例。[小规模参考](audit/verify.py) 独立建立 81 个分块半定规划。见[已知精度 30 组](audit/early.csv)和[匿名清单 51 组](audit/reference.csv)。SCS 最大绝对方差差异小于 `7.71e-9`。Clarabel 有 4 组 `optimal_inaccurate`，最大绝对差异小于 `3.42e-8`。
- [异质核查](audit/heterogeneous.py) 另做 38 次独立分块对照，记录于 [heterogeneous.csv](audit/heterogeneous.csv)，SCS 最大绝对差异小于 `5.58e-8`。还核查 108 个两组公式比较、40 个一般输入、七个倍增规模及无法闭合的反例。240 个受控算例中 10 个调用完整半定规划，最终最大相对间隙小于 `6.1e-9`。原始状态和残差保存在各 CSV。以上为浮点数核验。
- [文献原文和课程对应](READING.md) 列出所用正文位置。两个小型模拟布局来自 Topo 修订版 `65a72617`，种子 21。价格和噪声为数学压力情景。计算限于线性单分叉、连续输入、逐轮无固定费、私有增益跨轮固定的情形。未重做历史拟合或交流潮流。
- 核验环境为 Python 3.10.20、NumPy 2.2.6、Matplotlib 3.10.8、CVXPY 1.7.5、Clarabel 0.11.1、SCS 3.2.11、SymPy 1.14.0、TeX Live 2026。英文用 IEEEtran 和 BibTeX，中文用 XeLaTeX 和 Fandol。未提供本地 `report/author.tex` 时署名为 Individual Project。
