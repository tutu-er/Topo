# PROP 开发集结果

本目录把已完成的主实验整理成 15 份可直接读取的 CSV。先看 [active.csv](active.csv) 判断主动探测相对多一天被动数据的收益，再看 [matched.csv](matched.csv) 判断相近结算支出下，定向选单还有多少收益。被动辨识和消融分别见 [passive.csv](passive.csv) 与 [ablation.csv](ablation.csv)。

数据取自 [Topo 快照 56b395f0](https://github.com/tutu-er/Topo/tree/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study)，按已生成汇总表和实验记录整理。范围限开发集，未重算逐条原始记录、重跑求解或变更算法。实际馈线、EDP-M 及独立确认另列，不能将下表的 M 类结果外推到它们。

## 主结果

| 场景 | 5 天被动 | 6 天被动 | 8 天被动 | 5+1 无订单 | 5+1 主动 | 主动相对无订单的增益，百分点 [95% 区间] | 优 / 劣 / 平 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A 住户 | 97.56% | 99.13% | 99.53% | 99.20% | 99.43% | +0.23 [−0.03, 0.60] | 5 / 2 / 41 |
| M 微电网 | 93.78% | 96.89% | 98.63% | 96.65% | 99.60% | +2.95 [1.83, 4.20] | 29 / 2 / 17 |
| A + M | 95.67% | 98.01% | 99.08% | 97.93% | 99.51% | +1.59 [0.94, 2.33] | 34 / 4 / 58 |

**主动探测的收益集中于 M 类。** M 类 5+1 相对 6 天被动提高 2.71 个百分点。将第六天的日末处理也对齐，仅关掉订单，PROP 保留的表数从 2888/2988 提高到 2976/2988，精确识别的柜线从 40/60 提高到 52/60。A 类同一比较仅增加 7 表，区间跨零。合计 MAST 从 5852/5976 到 5947/5976，完整拓扑正确的算例从 53/96 到 79/96。

| M 类 5+1 | MAST | PROP 减该策略，百分点 [95% 区间] | 结算费用比 | 交付电量比 | 平均结算费用，元/天 |
| --- | ---: | ---: | ---: | ---: | ---: |
| PROP | 99.60% | — | 1.000 | 1.000 | 540.5 |
| RAND-H | 98.53% | +1.06 [0.65, 1.52] | 0.983 | 0.900 | 531.5 |
| EXC | 98.69% | +0.90 [0.35, 1.49] | 0.999 | 1.019 | 539.7 |
| RAND-F | 98.78% | +0.82 [0.41, 1.26] | 0.980 | 0.899 | 529.5 |

**相近费用下，M 类定向选单优于随机选单和最大化调节量。** 只看结算比至少 0.95 的 44 个 M 类 RAND-H 算例，增益为 1.16 个百分点 [0.72, 1.65]。EXC 在 M 类多交付 1.9% 的电量，MAST 仍落后 0.90 个百分点。A 类对应三项差值为 0.12、0.23、0.12 个百分点，区间均触及或跨过零。

## 读表约定

- 主数据包括 4 个固定拓扑 × 6 个种子（81–86）× 2 次负荷抽样 × 2 类用户，共 96 个算例。A 和 M 各 48 个、2988 个表位、60 条真实柜线。A 与 M 共享拓扑，开发集基础负荷按原曲线的 3 倍设置。详见[算例与计量口径](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/paper/procedure.tex#L635-L689)。
- 表中 `AM` 为 A 和 M 的合并结果。`5p0` 表示 5 天被动观测，`5p1` 表示 5 天被动加 1 天探测。NOORD 保留第六天数据和双初始解日末流程，禁用订单。6+0 只跑被动识别。所有 5+1 主结果使用 DUAL 的最终树，不拿日内 leader 或日志的中间树代替。
- MAST 是固定根后，两棵树能完全一致的最大子树所保留表数占比，按表数汇总。`path_pct` 为至变压器路径完全正确的表占比，`behind_pct` 只在柜后表中计算。`cabinets` 为下游表集合精确匹配的柜线数。`false_lines` 包含所有多余线路。F1 按线路计算。MAST 高不保证路径或整棵树全对。
- 后缀 `_pct` 为百分数，`_pp` 为百分点，费用比和电量比以 PROP 为 1。`f1_8d` 使用 0–1 标度，`f1_pct` 使用百分数。空白表示不适用或来源未报告，0 是实测值。保留原表精度，差值从原始计算结果摘取，可能与两列舍入值相减略有不同。
- 主要配对比较按算例对齐，优劣平以 PROP 为参照。主表的 95% 区间按种子与表数形成的 24 组做配对 bootstrap，同组包含关联的负荷抽样和 A/M 对应算例。`p_case` 是算例双侧符号检验，`p_cluster` 是 24 组双侧符号检验。早期报告中分组不同的区间不混用。子集以各表的实际分母为准。
- 每行 `source` 相对仓库的 `topology_study/` 给出源文件与行号，`matched.csv` 的 F1 另列 `f1_source`。可将路径接在 [固定版本前缀](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md) 的 `topology_study/` 后面定位。所有表均为 UTF-8 逗号分隔。

## 各表用途及边界

### 1. 被动识别和结构搜索

- [passive.csv](passive.csv) 比较 5、6、8 天的 MAST，其他指标仅对应 8 天。前 96 例和其中未用于基线容差整定的 48 例有重叠。SB 使用同类评分做局部搜索。RNJ 与 RG 在 81–83 上整定。Flynn 与 Park 为项目复现版。Park 仅跑 84–86，三个时长各有 24、17、11 例无树，按零计。`best9_oracle` 逐例按真值挑选九种构造器中最优者。见[基线说明](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/paper/procedure.tex#L691-L700)和[复现依据](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/paper/procedure.tex#L1217-L1222)。
- [ablation.csv](ablation.csv) 只列 8、6 天核心消融。跳过超过 9 个子分支节点的候选生成与交换、改用 SB 收尾，分别损失 41.05、42.55 个百分点。这个差值衡量宽节点搜索整套处理，不能全部归因于精确求解器。宽度罚项和重选同时移除的影响是联合效应。单独去掉罚项，8 天多余线路从 15 增至 28，6 天柜线反而多识别 2 条。无投票筛选时 8 天的平均耗时从 14.4 增至 65.5 分钟，首树求解限时停止从 0/96 增至 65/96。[消融定义](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/paper/procedure.tex#L724-L758) · [运行记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/remaining/READ_REMAINING.md#L298-L315)

### 2. 探测、对照和证书

- [active.csv](active.csv) 和 [noord_control.csv](noord_control.csv) 给出主动与两种被动对照、精确分子及求解状态子集。`proved_end` 要求两方日末拓扑节点求解均获最优证明，`proved_end_start` 另要求共同起点求解获证。前者在 M 类剩 41 例，仍为 2466/2476 对 2419/2476。A 用 P1.2R，M 用 P1.2M 修正电池及总功率上限后的结果，M 的 NOORD 沿用经核验的旧无订单行。旧模型有订单行和 OPT 对照未混入。[版本记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6209-L6227)
- [matched.csv](matched.csv)、[economics.csv](economics.csv) 和 [sensitivity.csv](sensitivity.csv) 对应 P1.3 共 768 个对照日。RAND-H 用逐时结算额随机选用户与方向，重复 5 次。RAND-F 随机安排时段，重复 2 次。EXC 在逐时目标下最大化总调节量，重复 1 次。先在算例内平均重复，柜线及多余线路数可为小数。支出比、交付电量比按总量计算。费用和订单统计按日，触及功率上限按有订单小时中距上限 1 W 以内的比例计算。M 类 EXC 该比例为 54.4%。敏感性两列分别独立筛选平均结算比 ≥ 0.95 或日末求解均获证的算例。[对照设置](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/paper/procedure.tex#L795-L807) · [噪声、支出与重复检查](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6328-L6362)
- [certificates.csv](certificates.csv) 统计所有重复的实际树数。PROP 5+1 识别 106/120 条真实柜线，正确认证 56/120 条，误证比例 **1/57**，分母为 56 条真证加 1 条误证。8 天被动误证为 1/61。全量审计优先于行内简化计数。`false_cabinets` 仅统计多余柜线。表中日末 MIQP 总数沿用源表的 4353，P1.2M 仅统计拓扑节点时为 3978，两处均无超时。两组计数都不含逐时采购问题。时间列在 5+1 行只算日末。[误证复核](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6363-L6369) · [被动证书](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6413-L6415)
- [transfer.csv](transfer.csv) 固定识别器，更换第六天的采购策略。相对无订单，PROP 数据使 RNJ、RG、SB 分别提高 3.8、2.9、1.4 个百分点。SB 对随机策略只取第一次重复。相对 RAND-H，其他识别器没有一致获益的证据。[迁移记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/remaining/READ_REMAINING.md#L6-L25)

### 3. 适用范围

- [layouts.csv](layouts.csv) 单列四个额外 A 类布局 A2s、A1b、A2s3、A2p2 的 48 例。5+1 相对 NOORD 提高 1.08 个百分点 [0.24, 2.54]，9 优、0 劣、39 平。这里只验证了合成的住户布局。[布局记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/remaining/READ_REMAINING.md#L144-L165)
- [robustness.csv](robustness.csv) 分组内比较。8 天电压噪声放大 1.5 倍和 2 倍，MAST 降至 91.7% 和 76.4%。2 倍噪声时 54/96 例触发缩短求解时限。在有柜线的 72 例中，柜线阻抗减半时从 98.9% 降至 80.4%。32 例长记录子集在 1.5 倍噪声下从 8 天 93.1% 升至 18 天 99.1%。长记录差值以同组 8 天正常噪声为基准。[扰动范围](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/P3/READ_ROBUSTNESS.md#L11-L22) · [长记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/remaining/READ_REMAINING.md#L230-L247)
- [value.csv](value.csv) 在 M 类 48 例中调整单位证据价值，以 20000/m 元为基准。四分之一、原值、四倍三档 MAST 均四舍五入至 99.6%，日均结算分别约 442、540、565 元，两个极端档各有 1 条误证。[实验记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/remaining/READ_REMAINING.md#L197-L213)
- [unmetered.csv](unmetered.csv) 是 A1、A2p 两个布局上种子 81 的附加试验。24 个有未计量负荷的算例全部检出，23 个位置正确，其中 14 个达到位置判定阈值。末行是 4 个无附加负荷的对照。[实验记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/remaining/READ_REMAINING.md#L276-L292)

### 4. 逐时采购求解

- [order_quality.csv](order_quality.csv) 用更长时间重求已保存的单小时问题。原 2264 个订单问题中 1303 个达到 20 秒时限，2259 个可按日志重建，含 1300 个超时问题。以原订单价值 V、已知最好可行值 B、最紧上界 U 计，已找到的改善为 Σ(B−V)/ΣU，未排除的改善为 Σ(U−B)/ΣU。全部可重建超时问题中，前者在 A、M 分别为 1.07%、0.62%，后者为 0.25%、1.32%。预定样本 A 94、M 128 个中，损失超过 5% 的小时占比均超过 10% 的验收线。[重建检查](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/P1/READ_ORDER_QUALITY.md#L57-L65) · [修正后的上界](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/P1/READ_ORDER_QUALITY.md#L91-L103)
- [order_solver.csv](order_solver.csv) 比较同批 2259 个问题的乘积形式与修正版平方形式，同起点、单线程、20 秒配置、1% 间隙。相对已知最好解的总损失，M 从 0.53% 降至 0.40%，A 从 0.92% 降至 0.76%，A 的改善区间包含零。运行中有一个乘积形式问题耗时 81 秒。对照中未检出错误上界，另在已知最优的 2560 个小问题中，平方形式有 3 个失败。PROP 仍用乘积形式。这些是离线订单目标的结果，未检验换用平方形式后闭环树精度的变化。[同限时对照](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6441-L6453) · [数值核验](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/P1/READ_FORMULATION_COMPARISON.md#L66-L88)
