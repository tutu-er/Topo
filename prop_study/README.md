# PROP 开发结果与七条 EDP 馈线的输入准备

截至 2026-12-26。这里将已完成的开发实验、旧实际馈线结果和新处理的负荷分开保存。所有准确率都来自已有记录。此次只做数据处理和结果复核，没有启动辨识、采购或独立确认。

## 从哪里开始

| 需要做什么 | 入口 | 口径 |
|---|---|---|
| 快速看结果 | [本地汇总工作簿](outputs/20261226/PROP.xlsx) | 三页分别展示筛选、历史 RF2 与主开发集，不合并分母 |
| 使用处理后的数据 | [筛选说明](screened/README.md) · [分馈线汇总](screened/summary.csv) · [本地目录](local/screened_inputs/) | 七条馈线，348 个保留表计，原始有功负荷 ×1，每户 480 小时 |
| 查主结果、消融和稳健性 | [结果导读](results/README.md) · [主动探测](results/active.csv) · [同预算对照](results/matched.csv) | 96 个 A/M 开发算例，4 种固定拓扑。使用最终双路径 DUAL 树 |
| 复核数值出处 | [本地上游原表清单](local/source_tables/manifest.csv) · [实际馈线旧结果](legacy_rf/README.md) | 记录版 56b395f0，逐行注明来源。历史 RF2 使用筛选前 422 户和 ×3 负荷 |
| 从代码追到数据 | [实现和实验版本](code/README.md) · [文件校验清单](code/manifest.csv) · [本地源码](local/code_snapshot/) | 以校正后 M 闭环和预算对照所用 fbe496d 为主，列出各阶段差异。非冻结版 |

Git 分支只收录汇总、说明、清单和处理程序。本地交付包额外包含上述工作簿、逐户输入、原表和代码快照。用户映射及电量曲线留在本地，分享时请遵循数据来源的许可和使用范围。

## 已完成的实验可以支持什么

- **被动识别**。96 个开发算例中，PROP 在 5、6、8 天的 MAST 依次为 95.67%、98.01%、99.08%。MAST 是与真树一致的最大保根子树所保留的表计占比。它与整棵树完全正确、逐户路径正确是三个不同指标。
- **主动探测**。M 类 48 例在五天被动后再探测一天，PROP 的 MAST 为 99.60%，同流程但禁用订单的 NOORD 为 96.65%。PROP 比相近支出的 RAND-H 和 EXC 高 1.06 和 0.90 个百分点。A 类相对 NOORD 的差值仅 0.23 个百分点，区间跨零。全部 96 例中，完整检查检出 1 条误证，分母为 57 条获证柜线。
- **实际馈线的历史基准**。原 RF2 的 7 条馈线等权 MAST 从 8 天的 70.3% 升至 20 天的 83.2%。20 天有 4/14 次整树完全正确。电压和测量误差来自仿真。旧试验的负荷倍率、用户集合和观测条件与本轮不同。

## 数据和代码复核

在包含 `prop_study/` 的目录运行。脚本使用 Python、NumPy，完整校验还需 SciPy。数据处理和离线复核均不调用求解器。

```powershell
# 仅用 Git 中的文件检查公开汇总和基础逻辑
python -B prop_study/verify.py

# 在本地交付包中，继续检查逐户数据、原表、代码哈希和树投影逻辑
python -B prop_study/verify.py --local
python -B prop_study/legacy_rf/export.py --check

# 使用含基准提交的本地 Git 仓库，还能逐个比对实际 Git 对象
python -B prop_study/code/export_snapshot.py --verify
```

[筛选说明](screened/README.md) 给出根据原始 OpenDSS 和开发负荷池重建输入的方法。历史报告只保留了按馈线归并的 RF2 结果。若找到包含复用行的 RF2 合并 JSONL，可以运行以下命令。该程序要求原有 PROP、SB 共 112 条记录齐全，且真树、时间窗口和各组原始 MAST 与记录相符。

```powershell
python -B prop_study/project_rf2.py <merged_rf2.jsonl>
```

程序只重新评价旧树在保留用户上的投影，结果默认保存在 `local/rf2_projected_without_refit.csv`。已用构造样例验证投影与交叉线路检查，尚无原始估计树可做正式重评分。要评估新场景，还需要在原始规模负荷和筛选后网络上重新生成观测、拟合和运行闭环。后续 M-Adaptive 的配置、实际采购与交付尚无结果。
