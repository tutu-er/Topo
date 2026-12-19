# 共用线路辨识与表计精度的获知时间

求解只依赖 NumPy，绘图再加 Matplotlib。建议用 Python 3.10 或更新版本。无需 Topo、网络数据或商业求解器。在脚本所在目录运行

```bash
python -m pip install -r requirements.txt
python robust.py
python checks.py
python figures.py
```

[robust.py](robust.py) 可以单独使用。[checks.py](checks.py) 用原始读数的加权最小二乘、单轮枚举和临界点核对结果。[figures.py](figures.py) 重新计算六幅图，输出到同级的 `figures/`。每幅图包含矢量 PDF、可编辑文字的 SVG 和 600 dpi PNG。

## 三种信息条件

每行代表一条组内侧支，按实际电表顺序给出标准差上限 `sd`。每块参考表的标准差上限为 1，参考表数 `n` 默认为 1。半数表标准差上限为 3 是压力测试情景。主表列出标准误差至多 1/4 所需的归一化调节平方和。标签表示精度上限分配给了哪块表。

| 输入 | 始终无标签 | 事后获知 | 事前获知 | 事前最佳单轮 |
|---|---:|---:|---:|---:|
| 六户 `[1,3]` | 95.328638 | 52.951877 | 32.000000 | 32.000000 |
| 十户 `[1,1,3,3]` | 27.416408 | 14.939204 | 10.472136 | 10.666667 |

前三列分别在各自的信息条件下优化。十户从事后到事前节省 29.90%，衡量提前获取信息的价值。比较设计时，分别固定信息、轮数或权重规则。

- **固定事前标签与单轮试验。** 读两块好表、另两户调节，需要 12。改成只读一块好表、另三户调节，需要 32/3，节省 11.11%。两块好表仍共用同一个有噪声的参考读数。
- **只放宽轮数。** 同样有事前标签，从最佳单轮到最佳两轮再省 1.82%。
- **固定事后标签。** 沿用无标签方案的探测比例并重算读数权重需要 15.096559，再优化比例节省 1.04%。

## 事前已知，直接构造至多两轮的方案

```python
import numpy as np
from robust import early

U, W, V = early([1, 1, 3, 3])  # unit energy and reference variance
B = 16 * V
U, W = U * np.sqrt(B), W / np.sqrt(B)
Y = (1 + np.diag([2, 3, 4, 5])) @ U  # reference already subtracted
print(U.shape, B, np.sum(W * Y))      # (4, 2), 10.47213595..., 1
```

`U` 每列是一轮，`W` 直接作用于减去同轮参考均值的读数 `Y`。读数是否使用由 `W` 决定。十户的后两块表不参与估计，但对应的负荷仍提供调节。给定单块参考表的实际方差上界 `sigma**2` 和目标标准误差 `delta`，取 `B = sigma**2 * V / delta**2`。

`early(sd, n)` 覆盖任意两条侧支，或任意规模且实际标准差上限只有一至两档、均不低于 1 的情形。当最小上限为 1 且至少有三条侧支时，若有 `m` 块好表，达到全好表下界当且仅当 `k*n <= 2*m*n + m*m`。这个判据允许其余各表上限彼此不同。未满足直接构造条件的多档输入会给出明确错误，完整包提供一般半定规划作数值参照。

## 事后获知，先选试验再配权重

```python
import numpy as np
from robust import estimate, probes, solve, weights

x, bounds = solve([1, 3], tol=1e-4)  # only the unordered profile is known
B = 16 * bounds[-1, 1]
U = probes(2, x, energy=B)
raw = np.tile([0.3, -0.2], (3, 1))  # common upstream offsets
raw[:2] += (1 + np.diag([2, 5])) @ U
Z = weights([3, 1], x)               # actual order revealed after probing
print(estimate(raw, x, Z, energy=B)) # 1 up to rounding
```

`solve(sd, rule="pair", n=1, tol=1e-12)` 在设计时先将列表排序。返回同向变化的能量比例 `x` 和每步的方差下界、上界。第零步是初值 1/2。两主例取 `tol=1e-4` 时只更新一次。其他输入按误差界判停。

`weights(sd, x, rule, n)` 按真实表序给出解码后的权重 `Z`。用 `fixed` 表示始终不提供标签，`meter` 限制同一块表的交叉响应权重相等，`pair` 开放所有交叉权重。设计和解算时选相同规则与参考表数。`estimate` 接受含参考表的原始矩阵，最后 `n` 行是参考表，列顺序和 `probes` 一致。这组接口针对事后或无标签的方阵试验。事前的矩形试验直接用上一节的 `W`。

## 图件

| 图名 | 内容 |
|---|---|
| `feeders` | 六户与十户的调节输入、参考表和争议线路 |
| `projection` | 十户两轮中的正交投影、调节矩阵和读数权重 |
| `coverage` | 一维凹目标的峰值以及达到全好表下界所需的表数 |
| `information` | 改变标准差上限后，三种信息条件各自的最小能量 |
| `weights` | 事后同一读表端对不同探测输入的权重 |
| `convergence` | 事后算法从 1/2 出发的相对方差间隙 |

## 可选复核与报告

以下命令用于含有 `audit/`、`results/`、`report/`、`notes/` 的完整工程。独立求解和绘图无需这些目录。

```bash
python -m audit.export
python -m pip install -r audit/requirements.txt
python -m audit.verify
python -m audit.general
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error notes/main.tex
```

- [结果表](results/energy.csv) 含十个案例的能量、同信息对照及比例调整上界。另存[事前的实际矩阵](results/early_plans.csv)、[规模临界点](results/threshold.csv)、[每轮上下界](results/iterations.csv)、[事后权重和输入](results/matrices.csv)、[噪声敏感性](results/sensitivity.csv)及[排版数值](results/values.tex)。`pct` 列已乘 100，`gap` 为未乘 100 的相对间隙。
- [独立复核](audit/verify.py) 直接建立未作排列对称化的半定规划。用 `reference(sd, "early", n)` 求已知任意正精度排列的数值参照值。其余规则只在小例枚举不同排列。复核输出见[事前 20 组](audit/early.csv)、[另外 39 组](audit/reference.csv)。后者还用独立的基底在精确有理数下重算给定比例的最优权重和误差界。求解器返回状态与约束残差单列记录。
- [多档精度的事前方案](audit/general.py) 用核范数凸规划恢复任意正精度排列的调节和读数矩阵。函数 `known(sd, n)` 还给出数值上下界。脚本包含四档精度下的一维上界不紧的反例，以有理数核查对偶证书。
- [文献与课程对应](READING.md) 标出阅读位置及外推边界。六户、十户的分支结构和归一化取自 Topo 模拟分组（修订版 `65a72617`，种子 21）。此次计算只用分组、线性响应结构和明示的精度参数，不重拟合历史数据或运行交流潮流。
- 测试环境为 Python 3.10.20、NumPy 2.2.6、Matplotlib 3.10.8。额外复核用 CVXPY 1.7.5、Clarabel 0.11.1、SymPy 1.14.0。编译采用 TeX Live 2026、IEEEtran、BibTeX、XeLaTeX 和 Fandol。缺少本地 `report/author.tex` 时署名为 Individual Project。
