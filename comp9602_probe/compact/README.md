# 共用线路辨识 · 独立计算与绘图

把四个文件放在同一目录即可。求解器只依赖 NumPy，出图再加 Matplotlib。无需 Topo、外部数据、商业求解器或网络。建议使用 Python 3.10 或更高版本。

```bash
python -m pip install -r requirements.txt
python robust.py
python checks.py
python figures.py
```

- [robust.py](robust.py) 包含权重、比例更新、试验生成和观测解算。单独复制它也能求解。
- [checks.py](checks.py) 从原始读数构造广义最小二乘问题，核对不同排列、试验能量、无偏性和最优方差。
- [figures.py](figures.py) 从头计算各图，输出到脚本同级的 `figures/`。运行会更新同名图片。每幅图都提供矢量 PDF、可编辑 SVG 和 600 dpi PNG。
- [requirements.txt](requirements.txt) 列出上述命令所需的两个包。

## 把一次试验跑通

```python
import numpy as np
from robust import estimate, probes, solve, weights

x, bounds = solve([1, 3], tol=1e-4)
B = 16 * bounds[-1, 1]               # sigma = 1, target standard error = 1/4
U = probes(2, x, energy=B)           # two columns, two trials

Y = np.tile([0.3, -0.2], (3, 1))     # common shift in each trial
Y[:2] += (1 + np.diag([2, 5])) @ U   # line gain h = 1, two private gains
Z = weights([3, 1], x)               # actual meter order revealed after probing
print(estimate(Y, x, Z, energy=B))   # 1 up to rounding
```

`solve(sd, rule="pair", n=1, tol=1e-12)` 只使用事前已知的标准差上限列表，内部先排序。列表长度是可调支路数 `k`，每项是相对一块参考表的**标准差倍数**。`n` 是参考表数。每行 `bounds` 给出单位能量、单位参考方差下最优方差的下界和上界。第零行对应初始比例 1/2。两主例设 `tol=1e-4` 时都只更新一次，其他输入按误差界自动判停。

`weights(sd, x, rule, n)` 需要按实际表序传入精度，规则和 `n` 与设计步骤一致。`fixed` 事前固定全部权重，`meter` 只按表加权，`pair` 给每个交叉响应单独加权。使用 `solve` 给出的 `x`。矩阵 `Z[i,j]` 对应第 i 块表对第 j 个输入的响应。`estimate` 接受含参考表的原始矩阵，前 `k` 行为组内表，末 `n` 行为参考表，列的顺序与 `probes` 相同。

## 怎样读结果

| 输入上限 | 事前固定 | 按表 | 按配对 | 配对额外节约，相对按表 |
|---|---:|---:|---:|---:|
| 六户 `[1,3]` | 95.329 | 52.952 | 52.952 | 0% |
| 十户 `[1,1,3,3]` | 27.416 | 16.004 | 14.939 | 6.65% |

表中三种策略都优化试验比例，列出达到标准误差 1/4 所需的归一化调节平方和 `B / sigma**2`。若希望标准误差不超过 `delta`，取 `B = sigma**2 * bounds[-1, 1] / delta**2`。这不是电费或用电量。若所有表都可能同时变差，最坏情形下精度标签不再节省能量。

| 图名 | 看什么 |
|---|---|
| `feeders` | 两棵候选树相差的支路、可调户和参考表 |
| `weights` | 同一颜色刻度下的三组交叉响应权重 |
| `profile` | 从单独调节到相关调节，最优能量在哪里 |
| `sensitivity` | 低精度表数与参考表精度如何分别影响收益 |
| `convergence` | 逐步计算的相对方差间隙与停止容差 |

## 可选复核与报告

这一节对应包含 `audit/`、`results/`、`report/` 和 `notes/` 的完整包。上述独立脚本不导入这些目录。

```bash
python -m audit.export
python -m pip install -r audit/requirements.txt
python -m audit.verify
```

- [原始能量](results/energy.csv)、[逐轮上下界](results/iterations.csv)、[扫描结果](results/sensitivity.csv)、[权重及输入](results/matrices.csv) 和 [LaTeX 数值](results/values.tex) 由 `audit.export` 生成。列名含 `pct` 表示百分数，`gap` 是未乘以 100 的相对误差界。
- [独立复核](audit/verify.py) 使用 CVXPY 和 Clarabel，逐一列举小例的不同精度排列，不预设对称结构。SymPy 把返回的浮点比例视为精确有理数，在独立基底上重新拟合权重、计算上下界。结果见 [reference.csv](audit/reference.csv)。只在小例使用枚举。`python -m audit.verify` 会更新这份参考表。
- 两种模型的联系、论文证据和课程页码见 [READING.md](READING.md)。[英文论文](report/main.tex) 把实际优化目标、精确凸化和数值证据分开。[中文推导](notes/main.tex) 第 2 页手算方差，第 3–5 页证明算法，第 6–8 页区分收益及适用条件。
- 主计算环境为 Python 3.10.20、NumPy 2.2.6、Matplotlib 3.10.8。独立复核用 CVXPY 1.7.5、Clarabel 0.11.1 和 SymPy 1.14.0。主例无随机采样。输入取自两个模拟分组，精度倍数为压力情景。旧版的历史拟合和交流回放留在独立的 `quality` 目录，本版不需要这些数据。

生成图片和数值后，从此目录运行以下命令。使用 TeX Live 2026、IEEEtran、BibTeX、XeLaTeX 与 Fandol 字体。LaTeX 包已附所需 PDF 图和数值文件。版本库未跟踪个人署名，缺少 `report/author.tex` 时以 Individual Project 编译。

```bash
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error notes/main.tex
```
