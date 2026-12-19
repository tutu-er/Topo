# 嵌套共用线路辨识的鲁棒探测设计

本目录的当前报告研究多条候选共用线。允许每条线实际存在或者收缩。给各个调节点选择一组带符号的调节量，使所有不同的树在阻值重新拟合后仍然可分，目标是让总二次成本最低。

- [英文提交稿源文件](report/main.tex) 使用 IEEEtran 双栏 10 pt，5 页。[中文推导](notes/main.tex) 共 24 页。前 12 页包括模型、手算、算法和主结果，第 14 页检验可否先分预算，第 15–18 页核查标称性能与鲁棒性的取舍。
- [独立代码与英文复现命令](nested/README.md) 只需 `nested` 子目录。主算法在 [design.py](nested/design.py)，算例在 [cases.py](nested/cases.py)，测量解码在 [readout.py](nested/readout.py)。
- [九例同目标对照](nested/results/summary.csv)、[共用预算份额的代价](nested/results/shares.csv)、[固定阻值与鲁棒代价](nested/results/nominal.csv)、[有理数核验](nested/results/certified.csv)、[阻值校准](nested/results/intervals.csv)、[独立带噪回放](nested/results/replay.csv)。
- [全文依据与课程页码](READING.md) 标明原文位置及其在本作业中的作用。英文报告第 4 页的调节权限比较和第 5 页的同权限比较使用不同的分母。

## 最短运行路径

只读一个文件时，先看 [十户示例](nested/example.py)。装好 CVXPY、Clarabel 和 NumPy 后，执行 `python nested/example.py`。它直接建立英文式 (6) 的三个矩阵约束，从原始测量列核对四轮试验的成本。

要看带上下界的牛顿算法，在当前目录执行 `python nested/design.py`。只需要 NumPy。演示将用六户、十户和 32 块组内表七条候选线依次输出成本区间。打印输入按单位成本归一化，达到单位分离距离时需再乘以可行成本的平方根。

## 复现图和报告

完整计算按 [nested/README.md](nested/README.md) 的顺序运行。仓库保留了结果文件，可直接从这些文件画图。两份文稿共用 `nested/figures` 中的矢量 PDF。

```bash
python -m pip install -r nested/requirements.txt
python nested/figures.py
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error report/main.tex
latexmk -cd -xelatex -interaction=nonstopmode -halt-on-error notes/main.tex
```

可在本地 `report/author.tex` 定义 `\newcommand{\studentname}{...}`。没有这个文件时显示 Individual Project。作者文件和生成的 PDF 不进入 Git。

## 标称成本上限放宽到 1% 的效果

[完整结果](nested/results/overlap.csv) · [按重叠表数汇总](nested/results/overlap_summary.csv) · [各方案的二阶矩阵与直接核查](nested/results/overlap_plans.csv) · [复现程序](nested/overlap.py)

维持 32 块组内表、8 块参考表及两套原有价格。父线覆盖 32 块表，子线前分出一个连续组。各组大小分别为 4、8、16，按对应大小等分表序，每个位置和两套价格都计算。两组比较都允许任意带符号的输入。标称费用衡量同一组方向在固定阻值下的成本，实际要保证最坏距离时按重拟合费用定标。

| 两条线共同覆盖 | 配置 | 相对任意标称最优，节省下界的中位数 | 相对允许 0.1% 且已优化保护的方案，节省中位数 |
|---|---:|---:|---:|
| 28 块 | 16 | ≥11.52% | 9.78% |
| 24 块 | 8 | ≥2.45% | 1.97% |
| 16 块 | 4 | ≥0.44% | 0.22% |

每个比例都以该配置对照组达到相同最坏距离的费用为分母。28 块重叠时，上表最后一列的逐例范围为 3.57%–21.88%。完全取消上限后，相对同一个 0.1% 对照的中位节省为 22.91%，标称费用相对标称最优的增幅中位数为 8.18%。这些探索性合成输入用于检验抵消机制。现场可能出现哪些结构及其频率尚未估计。

## 如何读结果

- 如果先固定每户预算份额，随后才得知能否协同，两种模式各自相对提前知道权限的最优值，最坏要多付多少？[shares.py](nested/shares.py) 同时优化两者。十户只多付约 0.0067%，七线例至少一种模式多付约 9.41%。这说明预算份额可能需要根据协同方式调整。
- 七线算例中，每轮最多两户的最优方案花费 3.41681，允许任意协同需要 1.65232。51.64% 衡量放宽参与人数限制的作用。若限制为每轮同号，即使允许所有户参与，证书仍给出 1.93004 的下界。
- 同样允许任意带符号的输入，在所有标称成本距最优值不超过 0.1% 的方案中，抵御阻值变化的最佳成本约 1.75223。相对它节省约 5.70%。十户的同口径只有约 0.31%。
- 七线例中，宽度从 3 缩到 0.221 后仍可沿用原方案，已核验相对最优性差距小于一千万分之一。十户各线满足证书的充分宽度为 0.136、0.032、0.032。若已知范围更窄，[intervals.py](nested/intervals.py) 说明如何逐盒分离，复杂度随窄区间线路数增长。
- 每轮允许参与的调节点数量、增益不确定性、平均方差与最大方差是不同问题。交流回放在两个小算例上另做验证。在最坏情形下达到规定距离所节省的费用，无法直接换算成平均判对率增幅。

旧单线、未知表计精度的问题保留在 [3df5df4c 版本](https://github.com/tutu-er/Topo/tree/3df5df4c/comp9602_probe/compact)。当前英文和中文文稿仅调用 `nested` 生成的图。
