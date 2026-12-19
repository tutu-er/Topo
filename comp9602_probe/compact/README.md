# 共用线路辨识中第二轮试验的价值

在一个分叉点的不同侧支施加带符号的连续负荷变化，估计一条可能存在的共用线增益。每行代表一条侧支，每列代表一轮。输入 `U` 和权重 `W` 都要在实际精度未知时确定。每行 `w_i` 与本户输入 `u_i` 正交以抵消未知支线压降。这使单轮中每户至多承担一种任务，两轮中却可兼任。程序最小化单位调节成本下的最坏估计方差。

## 一条命令比较十户和 32 块表

在解压后的根目录运行。示例只依赖 NumPy，画图用 Matplotlib，独立求解器和半定规划补算用 CVXPY 与 Clarabel。建议 Python 3.10 以上。

```bash
python -m pip install -r requirements.txt
python roles.py
```

[roles.py](roles.py) 打印两个主例的方案、平均方差、最坏方差、阈值和逐表贡献。十户有 4 块组内表和 1 块参考表。32 表算例另用 8 块参考表。给定参数可以直接取回试验矩阵。

```python
from allocation import Experiment
from many import instance, verify
from roles import thresholds, direct_two, design, two_trials
from single import single

ten = Experiment([2, 2, 1, 1], [1] * 4, n=1, extra=[8] * 4, count=2)
case = instance(32, 8, 96020, "shuffled")
for test in (ten, case):
    a = thresholds(test)
    greedy, delta = direct_two(test, a)
    joint, info = design(test)
    balanced = two_trials(joint, test)
    one, stat = single(test)
    for plan in (one, greedy, balanced, joint):
        print(plan.method, plan.W.shape[1], test.risk(plan.W), verify(test, plan))
    print("one lower, upper", one.lower, test.risk(one.W), stat["complete"])
    print("joint lower, upper", joint.lower, info["risk"])
    print("two-trial input", greedy.U)
    print("readout weights", greedy.W)
```

### 决策顺序和单位

- `Experiment(price, base, n, extra, count)` 输入均为**方差**和正单价。第 i 块表的方差上限为 `base[i] + extra[i] * theta[i]`。每个系数在 0 和 1 之间，合计不超过整数 `count`，同一情景贯穿各轮。`n` 为单位方差的参考表数。
- `Y` 是扣除同轮组外参考均值后的归一化平方电压降变化。估计量为 `(plan.W * Y).sum()`。若总调节预算改为 B，输入乘以其平方根，读数权重除以相同倍数，方差除以 B。
- `test.risk(W)` 加上最大的 `count` 项额外方差贡献。`test.risk(W, average=True)` 取恰有 `count` 项劣化、所有组合等可能的参照均值。两者使用同一组输入与权重。`info["theta"]` 是证明下界的混合系数，未用实测概率拟合。

### 选择算法

1. `thresholds` 对价格阈值二分，每步排序求另一个水位。默认 48 步，`trace` 记录二阶锥问题的上下界，`cone_lower` 也约束全部真实试验。`cone_upper` 仅在恢复成功后才可能作为试验上界。
2. 只准备做两轮可直接用 `direct_two`。排序、按相反方向加总横向长度，再按新方向投影。用 `1 - a["cone_lower"] / test.risk(greedy.W)` 估计最多还可节省的比例。无须先解半定规划或选表问题。
3. `design` 检查多边形闭合和原始风险。无法闭合或相对间隙超过 `1e-7` 时，调用 [conic.py](conic.py) 解完整半定规划。锥最优解无法闭合时，通过归一化数据插值到最长边等于其余边之和的位置，恢复两轮。`info["gap"]` 保留浮点舍入产生的微小负值。须结合绝对大小判读。
4. `two_trials` 从已求得的联合方案构造两轮。非零横向长度至多 12 个时也试全部符号，固定第一个符号以去掉整体反号。它给出可行上界，未声称是最优两轮。32 表中符号搜索将剩余改进空间从 0.00653% 降至 0.000005% 以下。
5. [single.py](single.py) 只为公平比较。`half` 使用固定人数与固定相对权重。`single` 搜索所有单轮角色分配，给出数值上下界，默认相对容差 `1e-8`、节点上限 20000。`complete` 为假时需保留剩余间隙。该搜索最坏可为指数级。

## 复现实验与绘图

已有随包 CSV 时直接运行 `python figures.py` 可重画 14 幅图。若需重做数值，按顺序执行以下命令。所有数据由脚本在本地生成，无须 Topo 或外部数据。

```bash
python role_checks.py
python single.py
python checks.py
python many.py
python evidence.py
python comparison.py
python -m audit.rates
python figures.py
```

[role_checks.py](role_checks.py) 检查 128 个不同输入的锥界、12 个独立锥对照和 5 个物理方案。[many.py](many.py) 生成通用锥参考解。[comparison.py](comparison.py) 复用相同参数，计算不同基准和实际方案。[audit/rates.py](audit/rates.py) 验证直接两轮构造、损失恒等式、费率判断与同质族，覆盖 4 至 4096 块表的指定规模。

| 结果 | 如何使用 |
|---|---|
| [逐例比较](results/comparison.csv) 和 [分组摘要](results/comparison_summary.csv) | 前两类逐表模型 `aligned` 和 `shuffled` 共有 160 例，另有 80 例匿名清单 `list` 用于对照 |
| [32 表矩阵](results/roles32.csv) | `half`、`prefix`、`one`、`greedy`、`folded`、`joint` 共六套方案，行内列出输入、读数权重、成本与风险。零列补齐至三轮 |
| [二分轨迹](results/thresholds.csv) | 逐规模统计锥问题相对间隙的中位数与最大值，每组 40 例 |
| [直接两轮](results/rates.csv) | `greedy_gap` 为 `100*(1-L/V2)`，另给残差、平均风险、先验界和可证明两轮最优的费率区间 |
| [通用锥解](results/many.csv) 和 [对照组](results/summary.csv) | 直接用 [allocation.py](allocation.py) 建二阶锥模型。`menu` 为增强候选集，包含优化权重的前缀 |
| [附录交点](results/patterns.csv) 和 [其他参考矩阵](results/exposure.csv) | 由 [evidence.py](evidence.py) 生成。后者的 `joint` 是通用求解器结果，按数值容差判断零行 |

[figures.py](figures.py) 输出矢量 PDF、可编辑文字的 SVG 和 600 dpi PNG。英文正文用 `feeders`、`roles`、`performance`。中文另用 `scaling`、`baselines`、`geometry`、`frontier`、`limits`、`costs`、`patterns`、`convergence`。`study`、`exposure`、`protection` 展示旧菜单和通用锥解，作为补充对照。

### 怎样解释结果

`k` 取 16、32、64、128，`n` 取 1 或 `k/4`，种子取 96020 至 96029。价格在 1 到 9 之间等比排列，基础方差和另一组数值分别取该网格的独立排列。比例组增量为前者的两倍，打乱组为后者的两倍。总限额均为 `k/4`。价格和精度是数学情景，无现场数据的统计含义。

| 每组 80 例的中位数 | 相对固定一半 | 相对最优前缀 | 相对最优单轮 | 保护最坏情景的平均方差代价 |
|---|---:|---:|---:|---:|
| 比例组 | 5.10% | 2.14% | 1.69% | 7.48%–7.68% |
| 打乱组 | 7.49% | 2.80% | 2.41% | 9.13%–9.19% |

前三列用各自对照方案的最坏方差作分母。末列为鲁棒方案的平均方差相对于最小平均方差的增幅，端点为中位数的浮点界，按两位小数显示。`vs_*`、`premium_*`、`third_upper`、`fee_two_*` 用百分数。`gap` 与 `one_gap` 是相对数。`vs_single_low` 和 `vs_single_high` 以两个方向的上下界计算。`fee1`、`fee2`、`fee5` 的费率分别取最优单轮调节成本的 1%、2%、5%。这三档下，直接两轮方案与平衡符号方案的轮数判断完全相同。

匿名清单省略 `extra` 后输入给 `Experiment`。另有 [robust.py](robust.py) 的 `design(sd, price, n, mode)` 接收**标准差**，用于附录的已知精度、平均和匿名排列情形。[strategies.py](strategies.py) 和 [screen.py](screen.py) 实现两档价格规则与增强候选集。4.0433% 和 0.713% 各自依赖附录假设，不能作为逐表问题的统一上界。

## 可选复核与报告

在完整复现包执行前述命令后，继续运行

```bash
python -m pip install -r audit/requirements.txt
python -m audit.general
python -m audit.verify
python -m audit.heterogeneous
python -m audit.single
python -m audit.certificate
python -m audit.compare
python -m audit.export
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error notes/main.tex
```

- [英文报告](report/main.tex) 为 IEEE 双栏 10 pt 共 5 页。[中文推导](notes/main.tex) 第 1–18 页讲正文，先读第 9–12 页可看十户、32 表和一般误差界。第 19–32 页为特殊情况的扩展证明。[课程内容与全文依据](READING.md) 列出相关段落。图、表由 [figures.py](figures.py) 和 [audit/export.py](audit/export.py) 生成。
- [分支定界对照](audit/single.py) 检查 153 个小输入和 40 个 16 表完整穷举。每个 16 表输入核查 65534 个非平凡集合。[有理区间证明](audit/certificate.py) 独立验证 32 表的单轮全局最优、20 行并列和 256 组符号，端点保存在 [certificate.csv](audit/certificate.csv)。运行时不要关闭 Python 断言。
- [逐例核查](audit/compare.py) 重算矩阵、原始约束和区间。160 个逐表输入中，152 个直接闭合，8 个经半定规划恢复两轮。最终相对间隙小于 `3e-9`。与另一通用锥求解流程的风险相对差小于 `3.57e-9`，各例数值上下界重合或相交。独立直接解 27 个逐表分块模型，SCS 绝对方差差异低于 `5.59e-8`。
- [附录符号核对](audit/general.py)、[小规模参考](audit/verify.py) 与 [异质核查](audit/heterogeneous.py) 保留原始状态。81 组小输入中 SCS 全部报告最优，最大绝对差低于 `7.71e-9`。Clarabel 有 4 组报告 `optimal_inaccurate`，最大差低于 `3.42e-8`。求解器精度检查均为浮点核验。
- 测试环境为 Python 3.10.20、NumPy 2.2.6、Matplotlib 3.10.8、CVXPY 1.7.5、Clarabel 0.11.1、SCS 3.2.11、SymPy 1.14.0、TeX Live 2026。英文用 IEEEtran 和 BibTeX，中文用 XeLaTeX 和 Fandol。未提供本地 `report/author.tex` 时署名为 Individual Project。
- Topo 版本 `65a72617`、种子 21 只给出两套模拟分组和线性化来源。本计算假定单分叉、私有增益跨轮固定、连续调节、共同参考误差和明确的方差集合。未重做历史拟合或交流潮流，结果为模型内方差和资源代价。
