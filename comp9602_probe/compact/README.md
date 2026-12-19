
# 异质调节成本下的共用线路鲁棒探测

同一次试验要决定两件事，哪些住户调节，以及如何从电压变化中估计共用线路的增益。两种设计拿到相同的调节单价与方差清单，都不知道各块表对应哪一项。平均设计最小化均匀排列下的平均方差。鲁棒设计最小化最坏排列方差。

## 独立运行

Python 3.10 或以上版本。在脚本所在目录运行以下命令。两组主算例和全部图只需要 NumPy、Matplotlib，无需 Topo 仓库或外部数据。

```bash
python -m pip install -r requirements.txt
python robust.py
python checks.py
python figures.py
```

[robust.py](robust.py) 提供直接算法。[examples.py](examples.py) 给出六户、十户、均值上限与价格敏感性算例。[checks.py](checks.py) 用原始参考读数、单轮枚举、等号和反例检验结果。[figures.py](figures.py) 生成六幅图，每幅均有矢量 PDF、可编辑 SVG 和 600 dpi PNG。

对未通过直接构造检验的一般输入，[conic.py](conic.py) 会调用一次半定规划。用 `python -m pip install cvxpy clarabel` 加装依赖。枚举排列只用于小算例独立验证，一般求解无需枚举。

```python
import numpy as np
from robust import design, protect, risk
from examples import capped

sd, price = [1, 1, 3, 3], [2, 2, 1, 1]   # 十户，依次为 A、B、C、E
for plan in [design(sd, price, mode="mean"),
             design(sd, price), capped(2.0)]:
    print(plan.method, plan.U.shape[1],
          risk(plan.W, sd, mode="mean"), risk(plan.W, sd))

q = design(sd, price)
B = 16 * risk(q.W, sd)                    # 参考方差为 1，目标标准误差为 1/4
U, W = np.sqrt(B) * q.U, q.W / np.sqrt(B)
Y = (np.ones((4, 4)) + np.diag([2, 3, 4, 5])) @ U
print(B, np.sum(W * Y))                   # 33.521835558...，1
```

- `sd` 是正的**标准差上限**，内部平方为方差。`price` 是各行调节平方的正单价，默认全 1。`n` 是单位参考表数，默认 1。行是组内侧支，列是一轮试验。`Y` 已减去每一轮的参考读数均值。
- `design(sd, price, n, mode)` 返回 `U, W, method, lower`，依次是单位成本输入、共用线路读数权重、求解路径和该目标的方差下界。`robust` 为未知排列下的最坏目标，`mean` 为均匀排列平均，`known` 将输入顺序当作已知标签。已知标签时也可调用 `early(sd, n=1, price=None)`，返回 `U, W, V`。
- `risk(W, sd, n, mode)` 评价固定方案。`protect(sd, price, radius, n)` 将目标改为 `(1-radius)*mean + radius*worst`。`capped(2.0)` 只用于指定的十户价格比 2 算例和直线段内的均值上限。一般均值约束可直接加入完整半定规划。
- `two` 表示两侧支分段公式，`sorted` 表示精度单价比排序与合向量构造，`balanced` 表示等长读数和混合下界同时取等，`adverse` 表示某个排列已给出可达下界。`SDP` 表示通过 [conic.py](conic.py) 求最优矩阵后恢复。该路径会比较实际风险和谱范数下界，若相对偏差超过 `5e-6` 会报错。数字下界按浮点数计算。

## 比较口径

表中方差以单位调节成本和单位参考方差计。最坏降幅的分母为平均设计的最坏方差。平均增幅的分母为最小平均方差。末列的基准是固定同价时的均衡读数方向，按真实单价重算最优输入。

| 户数 | 价格比 | 平均设计的最坏方差 | 鲁棒最坏方差 | 最坏降幅 | 平均增幅 | 相对沿用方向再省 |
|---|---:|---:|---:|---:|---:|---:|
| 六户 | 1.1 | 10.00000 | 6.24176 | 37.58% | 4.03% | 0.00% |
| 十户 | 1.1 | 2.75245 | 1.79209 | 34.89% | 3.51% | 0.17% |
| 六户 | 2 | 10.00000 | 7.94405 | 20.56% | 32.40% | 0.00% |
| 十户 | 2 | 2.75000 | 2.09511 | 23.81% | 19.72% | 8.30% |
| 十户 | 4 | 2.75000 | 2.11241 | 23.18% | 20.71% | 22.95% |

- 已知任意正方差和单价时至多两轮。排序上界可能不可达，例如 `sd=[1,1.2,2,3]`、同价、一块参考表时，排序方差下界 0.666529，实际最优为 2/3。
- 4.808164% 是同价、单参考、最小方差上限 1、至少三条组内侧支且标签已知时的最大单轮到多轮预算节省。它不限制未知排列下从平均设计改为鲁棒设计的收益。
- 隐藏标签时三轮总够，`sd=[1,1,3,3]`、`price=[2,2,2,1]` 严格需要三轮。两个同样大小的价格组各至少两条侧支时，最小最坏方差与最小平均方差之比最多为 `(1+sqrt(2))/2`。六户每组一条，不适用。
- 两种主例固定相同的精度清单，标签从未提供。十户价格比 2、平均方差不超过 2 时，最优最坏方差为 2.228275。更换标签获知时机属于另一项比较。

| 图名 | 内容 |
|---|---|
| `feeders` | 两种局部树、参与住户和参考表 |
| `geometry` | 投影、两轮镜像和三轮必要性 |
| `costs` | 两种公平对照、最坏方差降幅和平均代价 |
| `frontier` | 最坏与平均方差的最优边界及均值上限 |
| `limits` | 单轮改进紧界和鲁棒保护代价紧界 |
| `convergence` | 价格比 3、4、6 时的方差上下界相对间隙 |

## 可选复核与报告

完整工程中，先执行上面的独立运行命令，再运行

```bash
python -m pip install -r audit/requirements.txt
python -m audit.export
python -m audit.general
python -m audit.verify
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error notes/main.tex
```

- [主表](results/energy.csv) 含十组单价、方差与预算。[实际矩阵](results/matrices.csv) 记录单价比 2 的输入、权重以及三轮反例。[已知标签矩阵](results/early_plans.csv) 单列。其他结果为[价格扫描](results/sensitivity.csv)、[噪声扫描](results/stress.csv)、[前沿](results/frontier.csv)、[紧界和反例](results/threshold.csv)、[二分上下界](results/iterations.csv)和[排版数值](results/values.tex)。`pct` 列已乘 100，`gap` 为相对差，接近零处保留浮点舍入。
- [符号检查](audit/general.py) 用 SymPy 验证关键恒等式和取等实例。[独立检查](audit/verify.py) 逐一构造完整分块半定规划，使用 CVXPY 的 SCS 和 Clarabel。见[已知精度 30 组](audit/early.csv)及[隐藏标签 51 组](audit/reference.csv)。SCS 全部返回最优，最大绝对方差差异小于 `7.71e-9`。Clarabel 在容差 `2e-9` 下有 4 组 `optimal_inaccurate`，最大绝对差异小于 `3.42e-8`。原始状态、迭代数和约束残差均保留。警告不参与解析证明。
- [文献段落与课程对应](READING.md) 记录先前查阅的全文位置。六户和十户局部树源自 Topo 修订版 `65a72617`、种子 21。价格和噪声是指定的压力情景。计算只涉及单分叉线性模型，未重新拟合历史数据或运行交流潮流。上一版事前及事后标签对照可从任务分支提交 `38f96ce7` 追溯。
- 主环境为 Python 3.10.20、NumPy 2.2.6、Matplotlib 3.10.8、CVXPY 1.7.5、Clarabel 0.11.1、SCS 3.2.11 和 SymPy 1.14.0。图件使用 STIX，英文用 IEEEtran 与 BibTeX，中文用 XeLaTeX 与 Fandol。未提供本地 `report/author.tex` 时署名为 Individual Project。
