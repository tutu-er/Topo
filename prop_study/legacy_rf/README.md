# 7 条 EDP 开发馈线的历史结果

本目录整理两套历史仿真。原始资料提供线路、接入位置和用户有功负荷。历史试验把负荷放大至 3 倍并按熔断器限值截断，保留了零负荷用户。电压和量测误差由仿真给出。**原始负荷规模、筛选用户和 M-Adaptive 储能模型下的效果仍待测量。**

## RF2 被动辨识

7 条馈线共 422 个表计，各模拟两次。线路电阻下限为每根导线 0.5 mΩ。8、12、16、20 天均从同一段记录的第一个小时开始。每条馈线的两次仿真共用原始负荷和固定量测增益。不同天数和两次仿真之间存在相关性。

| PROP 指标 | 8 天 | 12 天 | 16 天 | 20 天 |
| --- | ---: | ---: | ---: | ---: |
| MAST，7 条馈线等权 | 70.3% | 73.6% | 80.9% | 83.2% |
| MAST，按表计合并，推算 | 571/844 | 604/844 | 669/844 | 694/844 |
| 完整路径正确率，馈线等权 | 41.5% | 47.8% | 53.4% | 52.6% |
| 线路 F1，馈线等权 | 64% | 73% | 75% | 70% |
| 整树完全正确 | 3/14 | 4/14 | 4/14 | 4/14 |

MAST 衡量最大一致子树保留的表计比例。F100 在 20 天时 MAST 为 95.9%，完整路径正确率约为 35%。分析单条馈线时应同时查看这两项。56 次 PROP 运行中有 39 次在最后一轮仍有节点子问题超时，不能据此断定局部最优。

- [rf2_passive.csv](rf2_passive.csv) 有 140 行，每行对应一条馈线、一种观察长度和一种方法。包含 PROP、SB、RG、RNJ 以及已知真树后从九种构造器中择优的参照。原表指标是两次仿真的均值。对每行枚举整数保留数，以两次合计表计数为分母、四舍五入至 0.1 个百分点，均有唯一解，记为 `mast_kept_inferred`。该列仅可用于合并统计。
- [rf2_prop_details.csv](rf2_prop_details.csv) 有 28 行，保留 PROP 详细结果。带 `_mean` 的线路数取两次均值，整树、证书和求解次数为合计。`overlap` 要求一对一配对后下游用户集合的交并比至少 0.5，`exact` 要求集合完全相等。线路电阻误差取完全命中线路绝对相对误差的上中位数。两列分差均为估计树 H 减去真树 H，负值表示估计树在该数据上得分更好。

## P1.1b 旧协议主动探测

这套试验使用原先的 1.0 mΩ 下限和按算例选取的起始日，按表计合并 MAST，置信区间按馈线重抽样。保留它自己的被动基线。与 RF2 对比时，线路口径、起始窗口和汇总权重均有差异。

- [edp_probing.csv](edp_probing.csv) 有 13 行，覆盖 14 个算例的被动、无订单日 NOORD 和主动探测结果。F1 用 0 到 1 表示。SB 未报告的区间、证书和求解总数留空。
- [edp_pairs.csv](edp_pairs.csv) 有 8 项配对比较，差值和区间的单位均为百分点。5+3 的 MAST 为 76.2%，对比 8+0 增加 5.3 点，95% 区间为 [−0.7, 11.1]，对比同天数 NOORD 增加 3.9 点，区间为 [−0.5, 7.9]。两项区间均包含零，主要增益来自 F95 和 F34。

## 来源和复核

GitHub 的 `tutu-er/Topo` 记录提交为 `56b395f0514b6bef03013f8fe9e3fa5b1587c150`。CSV 中的 `source_line` 或分表行号对应以下文件。

- [RF2 逐馈线原表](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/real_feeders/RESULTS_RF2.md) · [RF2 汇总及模型说明](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/real_feeders/REPORT_RF.md) · [RF2 读表代码](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/real_feeders/rf2_read.py)
- [P1.1b 原表](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/remaining/READ_REMAINING.md#L96-L137) · [P1.1b 配对统计](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/paper/scripts/lib.py)

在本目录运行以下命令。默认使用 `../local/notes/real_feeders/RESULTS_RF2.md` 和 `../local/notes/remaining/READ_REMAINING.md`，本地副本已对照 GitHub 的 Git 对象校验值验证。若无本地副本，请将上面两个指定版本的原表路径依次作为参数传入。脚本验证源文件的 SHA-256 后逐表比对。省略 `--check` 会重新生成四个 CSV。

```powershell
python export.py --check
```

此处保存的是原报告表格的可检索版本。核对内容包括方法与案例覆盖、跨表一致性、汇总数和配对分母。未取得 RF2 各次运行输出的估计树。筛选后重新计分需要逐次估计树和原、现表计映射，不能按删去人数修正历史准确率。
