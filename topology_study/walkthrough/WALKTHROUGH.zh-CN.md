# 拓扑识别代码解读

[English](WALKTHROUGH.md) · [查看逐行源码与中文注释](walkthrough.zh-CN.html)

编辑本页请修改 [NOTES.zh-CN.md](NOTES.zh-CN.md).


这套代码用每块电表的有功、无功和电压，推断哪些用户共用一段配电线路。算法 1 从已有量测估计一棵树。算法 2 从这棵树出发，在几种接线解释仍然接近时向用户购买短时功率调节，再用新量测比较这些解释。想知道一个算例究竟跑了什么，先读 [`run`](../standalone/run_case.py#L22)，再读 [`algorithm1`](../standalone/alg1.py#L41) 和 [`probe_day`](../standalone/topo/runs/probe_cert.py#L450)。

本文核对的源码版本为 `eb4e2da8`。独立版入口调用 `standalone/topo/`，研究版脚本调用 `ptid/`。`make_topo.py` 将研究版采用的开关固定下来，保留独立版入口可达的函数。因此独立版可以单独运行，研究版的消融实验和结果分析脚本仍从研究目录启动。[独立版说明](../standalone/README.md) · [两个算法的伪代码与源码对应表](../standalone/CORRESPONDENCE.md)

## 从一个算例开始

在 `topology_study/standalone/` 中运行以下命令。算例依赖 NumPy、SciPy、Gurobi 13.0.0 及可用许可证。阅读本页和构建代码解读仅需 Python 标准库。

```shell
python -m pip install -r requirements.txt
python setup_data.py
python run_case.py --layout M2p --seed 81 --draw 0
python run_case.py --layout M2p --seed 81 --draw 0 --probe
```

| 命令或参数 | 实际比较 | 结果位置 |
| --- | --- | --- |
| 不加 `--probe` | 全部 8 天均无指令，算法 1 在这 8 天上识别一次 | `alg1` |
| `--probe` | 同一个算例的前 6 天。一组全程被动，另一组先观察 5 天，在第 6 天逐小时探测 | `alg1` 为 6+0，`ladder.start` 为 5 天起点，`ladder.end` 为 5+1 终点 |
| `--probe --passive 7` | 双方均使用前 8 天，比较 7+1 与 8+0 | 同上 |
| `--probe --only-ladder` | 仅运行主动组，仍保留起点与终点 | `ladder` |

“同天数”指两组使用相同的基础负荷时段和噪声生成规则。主动组最后一天施加了指令，其功率与电压量测会随指令改变。把 `ladder.end` 与 `alg1` 比较，可以回答花钱探测是否优于多等一天。把它与 `ladder.start` 比较，还包含多一天量测本身的收益。

数据准备脚本从仓库的 `outputs/topology_study/` 和 `data_external/pvgis_oviedo_2019/` 复制文件。独立分发时可用 `python setup_data.py --from DIR`，其中 DIR 顶层应有 `edp_profiles.npz` 和 `pvgis_oviedo_2019/`。目前脚本只检查前者和后者的路径是否存在，若光伏目录里只有来源说明，也会打印 `data ready`。微电网算例还要有 `east.csv`、`south.csv`、`west.csv`，各 8,760 条光伏小时数据。独立版的 `topo/cases/edp.py` 只负责读取 NPZ，研究版 `ptid/cases/edp.py` 才包含从原始数据建库的入口。[复制脚本](../standalone/setup_data.py) · [研究版 EDP 数据入口](../ptid/cases/edp.py)

## 输入、真值和一条线路的含义

八种默认布局由四种结构配对构成。A1、A2s2、A2p、N0 分别表示一条柜线、两条嵌套柜线、两条并列柜线、无柜线。M1、M2s、M2p、M0 在对应结构上加入微电网负荷、光伏和电池。布局确定线路结构，seed 和 draw 改变所用的用户曲线等算例条件。数据池由 pool 参数选择，独立版命令默认使用开发池。[`case`](../standalone/cases.py#L27) · [`make_main`](../standalone/topo/runs/main_cases.py#L482)

仿真先生成每 15 分钟的功率，再求交流潮流，按小时平均后加入表计误差。若有 n 块表、T 个小时，识别器读入的 P、Q、Y 均为 T×n 数组，逐小时的 V0sq、Ppcc、Qpcc 长度为 T。Y 是变压器侧电压平方减用户侧电压平方，Ppcc、Qpcc 是公共连接点的总功率。输入使用标幺值。仿真知道接线和真实柜线。识别函数只接收量测，评分函数才将估计分组与真值比较。[`Simulator.hours`](../standalone/topo/runs/node_study.py#L210) · [`Meters.read`](../standalone/topo/runs/node_study.py#L182) · [`Case.truth`](../standalone/topo/runs/main_cases.py#L358)

一条共享线路用其下游叶节点编号的集合表示。假设线路 A 供电给 {0,1,2,3}，线路 B 只供电给 {0,1}，则 B 可以位于 A 下游。{0,1} 与 {1,2} 相交且彼此不包含，不能同时出现在同一棵辐射树。每块表单独的接户线和全体叶节点组成的总分组属于拟合基础项。识别结果主要记录其余共享分组，这也决定了线路 F1 和路径指标的含义。[`basis`](../standalone/topo/method/sets.py#L17) · [`laminar`](../standalone/topo/method/sets.py#L27) · [`is_line`](../standalone/topo/method/sets.py#L37)

## 算法 1 如何从被动量测得到一棵树

1. **决定是否加一处未计量净负荷。** 从 PCC 功率中减去各表功率和根据电压估算的损耗。若剩余有功均值与已计量总有功均值之比的绝对值达到 1%，模型增加叶节点 n。发电可使该比值为负。这个叶节点有功率序列，没有独立电压观测。[`balance`](../standalone/topo/method/model.py#L43) · [`load_share`](../standalone/topo/method/model.py#L51)
2. **给定结构后拟合阻抗，给每棵树评分。** 一段线路 C 对下游电表电压平方降的贡献为 `2(r_C P_C + x_C Q_C)`，沿电表到根的路径相加。P_C、Q_C 分别为该段下游总有功、总无功，r_C、x_C 各在 [0,1] 标幺内拟合。实现去除时间均值，并处理各表共享的 PCC 量测误差。[`Model.gram`](../standalone/topo/method/model.py#L151) · [`Fitter.rss`](../standalone/topo/method/model.py#L225)
3. **用评分权衡拟合与加线。** 设 S 是上述变换后的残差平方和，σ² 是同一组数据上饱和模型估出的方差，N=Tn，k 是候选树中非基础线路的条数。评分为 `H = S/(2σ²) + (p_s ln(N)/2 − λ) k`，越小越好。默认 p_s=2、λ=1.96。新增一条线只有在拟合改善足以补偿其复杂度时才有利。代码中的 `Fitter.rss` 已经除过 σ²，`score` 再将 `crit` 乘 N/2 得到 H。[`saturated_sigma2`](../standalone/topo/method/model.py#L86) · [`Fitter.crit`](../standalone/topo/method/model.py#L236) · [`score`](../standalone/topo/runs/node_study.py#L267)
4. **产生候选并求第一棵树。** 九棵初始树投票，每条线至少获三票才进入首轮候选池。根据需要扩展未计量负荷的位置。从空的共享线路集合和构树结果开始局部搜索，再把较好的可行树交给候选池上的混合整数二次规划（MIQP），首轮限时 900 秒。返回的下界只适用于该池和该次求解的目标尺度。[`builder_trees`](../standalone/topo/method/builders.py#L31) · [`solve`](../standalone/topo/method/identify.py#L144) · [`tree_miqp`](../standalone/topo/method/miqp.py#L105)
5. **边搜索边扩充线路。** 节点至多有 9 个子分支时，枚举可合并的子分支组合。更宽时用贪心初解启动限时 240 秒的节点 MIQP，并计入宽节点罚分。每轮尝试加线、在轮初和新增线路中重新选树（60 秒）、再交换线路。连续一轮树不变即停止，最多八轮。这里的稳定对应这套搜索步骤。[`best_addition`](../standalone/topo/method/search.py#L290) · [`node_price`](../standalone/topo/method/search.py#L253) · [`price`](../standalone/topo/method/identify.py#L186) · [`swaps`](../standalone/topo/method/identify.py#L215)
6. **修整并判定。** 检查根部替换和移动单个叶节点，按宽节点罚分剪枝。随后逐条移除“删后 H 上升不足 m=4.6”的最弱线路。对选定柜线候选，再检查节点其他分组以及每块表跨过这条线的替代树。若两项均达到 m 才标为通过。未计量负荷的位置单独比较，门槛为 `m + ln(50) ≈ 8.51`。这些检查限定在代码生成的替代结构内。[`finish`](../standalone/topo/runs/node_probe2.py#L208) · [`prune`](../standalone/topo/runs/main_cases.py#L508) · [`decided`](../standalone/topo/runs/node_probe2.py#L235) · [`certify`](../standalone/topo/runs/node_probe2.py#L152) · [`load_place`](../standalone/topo/runs/node_probe2.py#L124)

## 算法 2 如何决定下一小时是否买调节

1. **列出仍值得区分的接线。** 从当前树生成替代，尝试移一块表、删线、改一个子分支、补支线或在至少五个子分支的节点提出新线。若模型含未计量叶节点，还会移动它。普通问题以 m 为门槛，未计量负荷位置用 8.51。[`questions`](../standalone/topo/runs/probe_cert.py#L202) · [`target`](../standalone/topo/runs/probe_cert.py#L256)
2. **每小时重算评分。** 用截至此时的全部量测重拟合。新树的 H 严格低于当前树 H−m 才能成为新的领先树，必要时从新树重建问题集。比较上小时预测的证据与本小时实际分差变化，得到位于 [0.25,1] 的校准系数，折减对后续调节效果的预测。[`probe_day`](../standalone/topo/runs/probe_cert.py#L450) · [`kappa_of`](../standalone/topo/runs/probe_cert.py#L387)
3. **估计多买一次调节值多少钱。** 对每个未解决问题，代码比较“剩余时间全被动”和“每小时针对这一问题下单”的预计达标概率。后一概率比前一概率高多少、当前两棵树有多接近、距离判定还差多少，共同决定该问题的权重。这里的概率由评分差和设定的误差模型算出。预测一条线路对指令的电压响应时，`r + x tan(φ)` 最高取 0.1 标幺。这只作用于指令响应。[`question_weights`](../standalone/topo/runs/probe_cert.py#L347) · [`prediction`](../standalone/topo/method/probe.py#L84)
4. **筛选可执行的小时指令。** 对可调用户给出不同方向和幅度的报价，目标是所有问题相对于“不下单”的预期收益之和减去采购费。先在至多六名入选用户的菜单中精确枚举，再用所得解启动全菜单 MIQP，并比较重算后的目标值。每小时最多 12 户、2,000 元，每天最多 30,000 元。调节总幅度受功率上限约束，同时检查变压器有功上限和各候选树的预测电压带。全菜单求解目标间隙为 1%，时间参数为 20 秒，实际质量要对照可行值 J 和上界 bound。没有正净收益就不下单。[`order`](../standalone/topo/runs/probe_cert.py#L362) · [`shortlist_exact`](../standalone/topo/runs/probe_order_exact.py#L110) · [`order_miqp`](../standalone/topo/runs/probe_order_exact.py#L179)
5. **让指令在仿真里生效，再读下一小时。** 指令叠加到用户 P、Q 上，经交流潮流生成新量测。当日 24 个小时结束后，比较局部搜索后的领先树与全数据重新识别的树。二者均修整后，重识别树须比原候选好超过 m 才替换。[`Simulator.hours`](../standalone/topo/runs/node_study.py#L210) · [`day_end`](../standalone/topo/runs/probe_cert.py#L573) · [`refit`](../standalone/topo/runs/node_probe2.py#L260)

微电网算例的小时总功率上限取整个算例时段内、光伏与电池抵消前平均总需求的 25%，因此它用到了仿真给定的毛负荷。普通住宅则用已有量测中各表绝对有功的时间均值之和。微电网电池基线有自身的运行逻辑，探测指令是在预生成曲线上逐小时叠加，执行器没有按探测指令滚动更新下一小时的电池荷电状态。将该流程用于现场调度时，这两项信息和约束需要另行提供。[`order_cap`](../standalone/topo/runs/probe_cert.py#L245) · [`Case.mg_room`](../standalone/topo/runs/main_cases.py#L194) · [`Simulator.hours`](../standalone/topo/runs/node_study.py#L210)

## 怎么读 JSON 和汇总表

| 字段 | 它回答的问题 |
| --- | --- |
| `mast_kept`、`mast` | 两棵树各删去相同的若干块表后，最多还能保留多少块表使剩余拓扑一致？mast 是这个数量除以总表数，即最大一致子树（MAST）保留率。 |
| `right`、`behind` | 某块表到变压器沿途的所有共享分组是否全部正确？前者统计所有表，后者只统计真实柜线下游的表。无柜后电表时，单例 behind 为 null。 |
| `found`、`certified` | 有多少真实柜线出现在估计树中，其中多少通过局部替代检验？分母看 cabinets。 |
| `f1`、`extra` | 投影到电表的估计分组与真实分组有多少完全匹配？F1 等于匹配数的两倍除以估计数与真实数之和。extra 单独统计多报分组。 |
| `load_accuracy.path_right`、`place_decided` | 未计量负荷是否位于正确的整条路径上，以及本算法认为位置是否有足够分差？前者用仿真真值，后者只用评分。 |

例如真实共享分组为 {0,1}，估计为 {0,2}，另有一块表 3。分组 F1 是 0，因为没有完全匹配的共享线。只有表 3 的整条路径相同，right 是 1/4。删掉表 0 后，另外三块表在两棵树上都变为同一星形，所以 MAST 是 3/4。这三个数分别回答分组、路径和保留子树的问题。[`accuracy`](../standalone/cases.py#L53) · [`agreement`](../standalone/topo/method/mast.py#L68)

## 核查发现与实际影响

| 位置 | 核查结果 |
| --- | --- |
| 主动组错误证书 | `ladder_record` 只把已通过的**真实柜线**传给 accuracy，因此 `ladder.start/end.accuracy.certified_wrong` 按构造恒为 0。旁边的 `wrong` 有独立意义，但只统计覆盖**超过一半电表**的错误分组。当需要所有错误证书的总数时，现有主动组摘要没有这个计数。 |
| 多日费用与逐小时输出 | 当 `--k 2` 或更大时，`ladder.end.cost` 和 `hours` 只取最后一天。若要汇总所有探测日，从 [`ladder`](../standalone/alg2.py#L63) 返回的 `days` 逐日累加。其中的 `hourly` 可查订单和求解状态。单例命令的压缩 JSON 没有保留这张逐小时表。 |
| 批处理恢复与失败 | [`main`](../standalone/run_all.py#L59) 以布局、种子和 draw 三项判断是否复用。默认文件名能区分常用探测天数，但不同源码版本或手工复用同一 `--out` 时可混用旧结果。汇总时读取该文件中的全部成功行，即使当前只指定布局的一个子集也一样。算例异常会写 error 行，进程可以正常退出。报告结果时应核对计划、成功、失败三个分母。 |
| 短历史 | 方差估计要用残差自由度作除数，当前函数没有单独处理自由度为零的情形。历史记录中，seed 81 的 3+1 有 12/16 个算例完成。A2p、M2p 的两次抽样均有 74 块表，72 小时起始历史不足。这个数字属于已有实验。 |
| 旧版英文解读 | 部分段落沿用了旧电压系数与阻抗上限、旧探测天数、旧位置门槛，以及早期 E4 对照树。`RB_MAX` 也有一处旧代码行因注释换行而未被原生成器校验。本版按当前函数给出公式、命令与源码定位。 |

错误证书的两处筛选可直接从 [`ladder_record`](../standalone/run_case.py#L45) 与 [`outcome`](../standalone/topo/runs/node_probe2.py#L175) 对读。短历史的原始记录见[既有实验报告](../experiments/node_miqp/EXPERIMENTS.md#L120)。

## 研究版的 E1–E6 如何对应独立版

| 实验 | 比较对象 | 读代码的位置 |
| --- | --- | --- |
| E1 发现柜线 | 在同一批数据上比较初始构树结果、基线 SB 和 X240。SB 跳过宽节点 MIQP，末端处理也有差别。 | [`one`](../ptid/runs/main_cases.py#L959) → [`measures`](../experiments/node_miqp/diagnostics/arm_compare.py#L35) |
| E2 组件消融 | 用贪心替代宽节点 MIQP（XG）、首轮降为一票（X1）、关掉重新选树／交换／末端处理／阈值删线（XN／XW／XE／XD），或取消宽节点附加罚分（X0）。 | [`arm_settings`](../ptid/runs/main_cases.py#L894) → [`passes`](../standalone/topo/method/identify.py#L310) |
| E3 节点求解时限 | 将节点和证书时限延长至 3,600 秒（XC），用逐节点状态和间隙对照常规配置。 | [`node_miqp`](../standalone/topo/method/search.py#L84) · [`node_label`](../standalone/topo/runs/node_study.py#L353) |
| E4 主动／被动对照 | 原八天方案比较 7+1 与 8+0。总天数改为 6 或 4，则分别比较 5+1、3+1 与 6+0、4+0。当前分析脚本从 `proposed` 读取全被动树，额外修整的 `proposed_finished` 留作诊断。 | [`full`](../ptid/runs/main_cases.py#L1591) → [`head`](../ptid/runs/probe_cert.py#L895) → [`main`](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L53) |
| E4b 探测组件消融 | 从同一起始树重放探测日，每次切换一种设计，如校准、权重、候选补线或日末搜索，再比较费用、逐小时决策和终点。 | [`job`](../experiments/node_miqp/diagnostics/day_replay.py#L21) · [`day_aims`](../experiments/node_miqp/diagnostics/attention_check.py#L121) |
| E5 未计量负荷 | 同一布局改变接入点、功率占比或负荷类型。核对 1% 门限是否触发、估计路径是否正确、位置是否达到 8.51 的判定门槛。 | [`hidden_instances`](../ptid/runs/main_cases.py#L621) · [`load_place`](../standalone/topo/runs/node_probe2.py#L124) |
| E6 灵敏度 | 改变量测天数、电压噪声和柜线电阻后，重新运行同一识别方法。 | [`with_settings`](../ptid/runs/main_cases.py#L1207) → [`run`](../ptid/runs/main_cases.py#L1226) |

研究脚本应在 `topology_study/` 中用 `python -m ptid.runs.main_cases` 启动。具体的布局、数据池、预算、输出和种子以对应实验登记命令为准。冻结后续实验也在该记录中。[实验登记与版本记录](../experiments/node_miqp/EXPERIMENTS.md)

## 已验证到哪一层

文档构建会解析 Python 定义，核对每条注释中的代码能否在指定函数或模块内唯一定位。更改源码后，可从 `topology_study/` 运行 `python walkthrough/build.py` 重新生成两种语言的网页和 Markdown。网页将源代码和中文解释并排展示，Markdown 可点击行号进入源文件。

`python check_equivalence.py --quick` 做源码、名称、配置和导入检查。完整命令还对比两条算法 1 调用路径在三个测试馈线算例上的树与迭代轮数，并在 12 块表的短算例上逐小时比对独立版和研究版的探测指令（含、无未计量负荷各一次）。若旁边没有研究包 `ptid/`，第 1、3、4、7 项会返回 `skipped`，外层仍打印 `[ok]`。算法 1 的三例比较使用同一 `topo` 包重组研究调用路径。项目在 `39f1dd0` 留有七项通过的记录。本次核查重建并检查了文档，未重跑 Gurobi 数值实验。[检查脚本](../standalone/check_equivalence.py) · [对应运行记录](../experiments/node_miqp/EXPERIMENTS.md#L570)

# 按文件阅读源码

## standalone/topo/method/sets.py


代码用线路下游有哪些表计来表示树。表计编号为 0 至 n−1，建模时用 n 表示额外的未计量负荷。每个节点对应一组叶节点，按编号排序。包含至少两个、少于全部叶节点的一组表示一条待辨识线路。同一棵辐射状树中，任意两组要么互不相交，要么一组包含另一组。


### 模块级代码 ([sets.py:1](../standalone/topo/method/sets.py#L1))



- [sets.py:9](../standalone/topo/method/sets.py#L9) `from itertools import combinations`: 用组合枚举线路对或子节点的组合。

### canonical ([sets.py:12](../standalone/topo/method/sets.py#L12))


把每组叶编号排序，去掉重复组，再按大小和编号排列。由此可以直接比较两次迭代的树，或判断候选树是否已经出现过。


- [sets.py:14](../standalone/topo/method/sets.py#L14) `return tuple(sorted({tuple(sorted(int(i) for i in C)) for C in family}, key=lambda C: (len(C), C)))`: 用集合去重，把 NumPy 整数转成普通整数，再生成顺序统一的元组。

### basis ([sets.py:17](../standalone/topo/method/sets.py#L17))


每棵树默认带有单叶集合和全部叶节点的集合，分别表示末端支路与公共干线。这些集合参与拟合，新增线路的计数只包括其余集合。


- [sets.py:18](../standalone/topo/method/sets.py#L18) `return canonical([*((i,) for i in range(leaves)), tuple(range(leaves))])`: 为每个叶节点建立单元素集合，再加入全集。

### compatible ([sets.py:21](../standalone/topo/method/sets.py#L21))


两条线路可以共存的条件是，下游叶节点集合互不相交，或一个包含另一个。


- [sets.py:24](../standalone/topo/method/sets.py#L24) `return not a & b or a <= b or b <= a`: 检查两个集合是否满足上述三种情形中的任意一种。

### laminar ([sets.py:27](../standalone/topo/method/sets.py#L27))


检查候选线路能否组成层次一致的辐射状拓扑。算法用它筛查候选树、当前领先的树以及最终保留的树。


- [sets.py:34](../standalone/topo/method/sets.py#L34) `return all(compatible(a, b) for a, b in combinations(S, 2))`: 逐对检验线路集合是否相容。

### is_line ([sets.py:37](../standalone/topo/method/sets.py#L37))



- [sets.py:38](../standalone/topo/method/sets.py#L38) `return 1 < len(C) < leaves`: 只有大小在 2 至叶节点总数减 1 之间的集合才作为待辨识线路。

### lines_of ([sets.py:41](../standalone/topo/method/sets.py#L41))



- [sets.py:42](../standalone/topo/method/sets.py#L42) `return canonical(C for C in family if is_line(C, leaves))`: 过滤单叶集合与全集，再统一排序和去重。

### children ([sets.py:45](../standalone/topo/method/sets.py#L45))


在一个节点的所有真子集中，挑出没有被其他真子集包含的那些组。它们就是直接子节点，新增线路和换线都从这些子节点出发。


- [sets.py:47](../standalone/topo/method/sets.py#L47) `nodes = canonical([*family, *basis(leaves)])`: 汇总待辨识线路、单叶集合和根节点。
- [sets.py:50](../standalone/topo/method/sets.py#L50) `inside = [C for C in nodes if set(C) < set(v)]`: 找出严格包含在节点 v 内的所有组。
- [sets.py:51](../standalone/topo/method/sets.py#L51) `out[v] = canonical(C for C in inside if not any(set(C) < set(D) for D in inside))`: 只保留其中按包含关系最大的组，从而排除孙节点及其后代。

### unions ([sets.py:55](../standalone/topo/method/sets.py#L55))


一个有 k 个直接子节点的节点可以加一条线，把其中 2 至 k−1 个子节点接到共同上游。直接合并完整子树能保留原有线路之间的包含关系。


- [sets.py:58](../standalone/topo/method/sets.py#L58) `return [tuple(sorted(i for b in c for i in b)) for size in range(2, k) for c in combinations(blocks, size)]`: 枚举所有这样的并集，共有 2^k−k−2 个。子节点数较大时，主算法改用节点混合整数二次规划寻找候选。

### crossing_map ([sets.py:61](../standalone/topo/method/sets.py#L61))



- [sets.py:64](../standalone/topo/method/sets.py#L64) `return {C: frozenset(D for D in lines if not compatible(C, D)) for C in lines}`: 为每条候选线记录与它交叉的线路。局部搜索加入该线时，可以同时删去相冲突的线路。

## standalone/topo/method/labels.py


从一条线路的叶节点中提取电表分组。如果未计量负荷为 n，集合 M 和在 M 中加入 n 后的集合对应相同的电表。


### grouping ([labels.py:12](../standalone/topo/method/labels.py#L12))



- [labels.py:14](../standalone/topo/method/labels.py#L14) `M = tuple(i for i in C if i < n)`: 保留编号小于 n 的叶节点，去掉负荷叶。
- [labels.py:15](../standalone/topo/method/labels.py#L15) `return M if 1 < len(M) < n else None`: 分组必须含 2 至 n−1 个表计，其他情况返回空值。

## standalone/topo/method/model.py


每小时记录各表计的有功 P、无功 Q 和电压平方差 Yᵢ=V₀²−Vᵢ²。线性化配电潮流把 Yᵢ 近似为路径上各线压降 2(rP+xQ) 之和，每一项中的 P、Q 是该线下游功率，电阻 r 和电抗 x 分别限制在 [0,1] 标幺。树的评分 H=RSS/(2σ²)+βk 越小越好，其中 RSS 是经去均值和白化后的残差平方和，σ² 为估计噪声方差，k 为待辨识线路数，β 为每条线的惩罚。内部使用 crit=2H/N，N 是小时数乘以表计数。


### 模块级代码 ([model.py:1](../standalone/topo/method/model.py#L1))



- [model.py:26](../standalone/topo/method/model.py#L26) `BOUND = 1.                    # upper bound of every r_C and x_C (pu: 0.8 ohm at 0.4 kV, 200 kVA); the registered code's 2,`: 电阻和电抗的拟合上限均为 1 标幺，在 0.4 kV、200 kVA 基准下相当于 0.8 Ω。
- [model.py:28](../standalone/topo/method/model.py#L28) `GATE = .01                    # the unmetered power is modelled when |its mean| >= 1% of the metered mean power`: 未计量有功均值占已计量总有功均值的比例，绝对值达到 1% 时引入负荷叶。
- [model.py:29](../standalone/topo/method/model.py#L29) `_ENV = None`: 每个进程首次求解时创建一个 Gurobi 环境。

### env ([model.py:32](../standalone/topo/method/model.py#L32))



- [model.py:36](../standalone/topo/method/model.py#L36) `_ENV = gp.Env(empty=True)`: 关闭常规求解日志，同一进程的模型复用这个环境。

### balance ([model.py:43](../standalone/topo/method/model.py#L43))


公式（2）估计未计量净功率。从变压器公共连接点（PCC）的总功率中减去各表计功率及其估算线路损耗，差额也会包含测量和损耗近似误差。


- [model.py:45](../standalone/topo/method/model.py#L45) `v0 = np.sqrt(V0sq)[:, None]`: 求每小时变压器侧的电压幅值，并转换成列向量。
- [model.py:46](../standalone/topo/method/model.py#L46) `v = np.sqrt(V0sq[:, None]-Y)`: 根据平方差还原各表计的电压幅值。
- [model.py:47](../standalone/topo/method/model.py#L47) `rise = (v0-v)/v`: 用相对压降估算损耗修正系数。实现将各表计功率乘以 1+rise 折算到变压器侧。
- [model.py:48](../standalone/topo/method/model.py#L48) `return Ppcc-(P*(1+rise)).sum(1), Qpcc-(Q*(1+rise)).sum(1)`: 分别返回每小时的未计量有功和无功估计。

### load_share ([model.py:51](../standalone/topo/method/model.py#L51))


以有功均值之比判断是否建模。取绝对值判定阈值，所以负残差表示的未计量净发电也可进入模型。


- [model.py:56](../standalone/topo/method/model.py#L56) `return float(np.mean(u[0])/np.mean(P.sum(1)))`: 用未计量有功的时间均值除以所有表计总有功的时间均值。分母为零时该统计量无定义。

### gls_gamma ([model.py:59](../standalone/topo/method/model.py#L59))


所有电表的 Y 都使用同一 PCC 电压，因而含有共同测量误差。这里计算白化变换的权重，使拟合正确加权这一共同误差方向。


- [model.py:62](../standalone/topo/method/model.py#L62) `rho = float(np.mean(V0sq**2)/np.mean((V0sq[:, None]-Y)**2))`: 利用 PCC 和表计电压四次方的均值之比估算共同误差相对强度。
- [model.py:63](../standalone/topo/method/model.py#L63) `return 1.-1./math.sqrt(1.+n*rho)`: 返回使假定协方差 I+ρ11ᵀ 白化所需的权重 γ。

### parameters_per_line ([model.py:66](../standalone/topo/method/model.py#L66))


这是历史上按数据选择每条线路参数数目 p_s 的函数，比较无功变化中有多少无法由有功变化解释。当前 Model 的默认路径在此前已把 p_s 设为 2，因此不会调用这个自动选择分支。


- [model.py:72](../standalone/topo/method/model.py#L72) `coef = float(pd[:, i]@qd[:, i])/max(float(pd[:, i]@pd[:, i]), 1e-300)`: 对单个表计去均值后的无功按有功做一元回归。
- [model.py:73](../standalone/topo/method/model.py#L73) `resid = float(np.linalg.norm(qd[:, i]-coef*pd[:, i]))`: 求回归剩余部分的二范数。
- [model.py:74](../standalone/topo/method/model.py#L74) `votes += level > 0 and resid > k*math.sqrt(2)*pq_sigma*level`: 当剩余变化超过按表计误差设定的阈值时，这只表计投一票。
- [model.py:75](../standalone/topo/method/model.py#L75) `return 2 if votes > P.shape[1]/2 else 1`: 超过半数表计投票时返回 2，否则返回 1。

### time_basis ([model.py:78](../standalone/topo/method/model.py#L78))



- [model.py:81](../standalone/topo/method/model.py#L81) `X = np.ones((T, 1)) if u is None else np.column_stack([np.ones(T), *u])`: 构造待投影掉的时间方向，包含常数列，建模未计量负荷时还包含其有功和无功序列。
- [model.py:82](../standalone/topo/method/model.py#L82) `U, s, _ = np.linalg.svd(X/np.linalg.norm(X, axis=0), full_matrices=False)`: 用奇异值分解求这些方向张成空间的正交基。

### saturated_sigma2 ([model.py:86](../standalone/topo/method/model.py#L86))


用饱和模型估计 σ²。每对电表之间的电阻响应和电抗响应均可自由拟合，只保持矩阵对称。若有未计量负荷，也先去除其时间方向。因此同一批数据和同一负荷设定下，各候选树可以使用相同的噪声尺度。


- [model.py:94](../standalone/topo/method/model.py#L94) `Pp, Qp, Yp = drop(P), drop(Q), drop(Y-gamma*Y.mean(1, keepdims=True))`: 对 P、Q 和已白化的 Y 去除上述时间方向。
- [model.py:95](../standalone/topo/method/model.py#L95) `ii, jj = np.triu_indices(n)`: 取上三角索引，每一对表计在两个方向共用同一系数，分别建立有功和无功两套系数。
- [model.py:104](../standalone/topo/method/model.py#L104) `theta, _, rank, _ = np.linalg.lstsq(F, Yp.ravel(), rcond=1e-10)`: 拟合最小二乘模型，并保留设计矩阵的数值秩。
- [model.py:106](../standalone/topo/method/model.py#L106) `dof = (T-E.shape[1])*(n-int(gamma == 1.))-int(rank)`: 剩余自由度等于投影后的有效观测维数减去设计矩阵的秩。
- [model.py:107](../standalone/topo/method/model.py#L107) `return sse/dof`: 用残差平方和除以剩余自由度。需要自由度为正，后续评分还要求所得方差有限且大于零。短历史或退化数据可能破坏这两个条件。

### Model ([model.py:111](../standalone/topo/method/model.py#L111))


保存一条馈线的一批观测经处理后的结果，供多棵候选树复用。


### Model.__init__ ([model.py:114](../standalone/topo/method/model.py#L114))



- [model.py:122](../standalone/topo/method/model.py#L122) `self.leaves = n if u is None else n+1`: 有未计量负荷时叶节点数变为 n+1。新叶有功率序列，没有独立电压观测。
- [model.py:123](../standalone/topo/method/model.py#L123) `self.gamma = gls_gamma(V0sq, Y)`: 计算电表间共同误差的白化权重。
- [model.py:124](../standalone/topo/method/model.py#L124) `self.sigma2 = saturated_sigma2(P, Q, Y, self.gamma, u)`: 从同一批数据估计噪声方差。
- [model.py:125](../standalone/topo/method/model.py#L125) `flows_p = P if u is None else np.column_stack([P, u[0]])`: 在表计有功矩阵尾部加入未计量有功列，无功同理。
- [model.py:127](../standalone/topo/method/model.py#L127) `self.Pt, self.Qt = flows_p-flows_p.mean(0), flows_q-flows_q.mean(0)      # offsets removed from the flows`: 每个功率序列减去自身时间均值。
- [model.py:128](../standalone/topo/method/model.py#L128) `Yt = Y-self.gamma*Y.mean(1, keepdims=True)                              # S on the meters, then offsets`: 对每个时刻的电压平方差向量施加白化变换。
- [model.py:129](../standalone/topo/method/model.py#L129) `self.Yt = Yt-Yt.mean(0)`: 各表计的白化电压序列再减去各自时间均值。
- [model.py:130](../standalone/topo/method/model.py#L130) `self.yy = float(np.sum(self.Yt**2))/self.sigma2`: 保存变换后响应的平方和除以方差，即所有拟合系数均为零时的加权残差。
- [model.py:133](../standalone/topo/method/model.py#L133) `self.alpha = (self.p_s*math.log(self.N)-2*lam)/self.N`: 在 crit 单位下，每条线路的基本惩罚为 (p_s ln N−2λ)/N，默认 λ=1.96、p_s=2。

### Model.without_load ([model.py:137](../standalone/topo/method/model.py#L137))



- [model.py:142](../standalone/topo/method/model.py#L142) `other.Pt[:, self.n] = 0.`: 把额外负荷的有功和无功列都置零，保留相同观测和方差，供后续比较有负荷与无负荷的拟合。

### Model.flow ([model.py:146](../standalone/topo/method/model.py#L146))



- [model.py:149](../standalone/topo/method/model.py#L149) `return F[:, list(support)].sum(1)`: 汇总该线路下游所有叶节点的去均值功率，得到逐小时线路潮流。

### Model.gram ([model.py:151](../standalone/topo/method/model.py#L151))


批量计算拟合所需的内积。每组 C 提供电阻和电抗两列。电阻列在时刻 t、表计 i 对应的元素，是 C 的两倍下游有功乘以白化后的归属权重，无功同理。


- [model.py:160](../standalone/topo/method/model.py#L160) `Z[k, list(C)] = 1.`: 用矩阵 Z 记录每个候选组包含哪些叶节点。
- [model.py:161](../standalone/topo/method/model.py#L161) `W = Z[:, :self.n]-self.gamma*Z[:, :self.n].mean(1, keepdims=True)`: 只在有电压观测的 n 个表计上计算权重，取归属指示值减 γ 乘以该组电表占比。
- [model.py:162](../standalone/topo/method/model.py#L162) `A, B = 2*(self.Pt@Z.T), 2*(self.Qt@Z.T)`: 计算每个候选组各小时的两倍有功与两倍无功，对应压降公式中的系数 2。
- [model.py:164](../standalone/topo/method/model.py#L164) `G = np.block([[(A.T@A)*Wg, (A.T@B)*Wg], [(B.T@A)*Wg, (B.T@B)*Wg]])/self.sigma2`: 利用时间方向和表计方向内积可分解这一点，直接构造归一化矩阵 FᵀF/σ²。
- [model.py:166](../standalone/topo/method/model.py#L166) `b = np.r_[(A*V).sum(0), (B*V).sum(0)]/self.sigma2`: 构造归一化右端项 FᵀY/σ²，此处 Y 已变换。

### factor ([model.py:170](../standalone/topo/method/model.py#L170))


对上述内积矩阵做特征分解，把平方残差改写为较小的最小二乘项加常数，后续拟合的行数取决于保留的数值秩。


- [model.py:173](../standalone/topo/method/model.py#L173) `keep = w > max(float(w.max()), 0.)*1e-13`: 丢弃与最大特征值相比低于数值阈值的方向。
- [model.py:176](../standalone/topo/method/model.py#L176) `return A, c, yy-float(c@c)`: 返回降维后的矩阵、响应以及无法由保留方向解释的常数项。

### factor_scaled ([model.py:179](../standalone/topo/method/model.py#L179))


先把有效列归一化，再分解内积矩阵，降低树 MIQP 中的系数量级差异。


- [model.py:184](../standalone/topo/method/model.py#L184) `d = np.sqrt(np.maximum(np.diag(G), 0.))`: 由内积矩阵对角线得到各列范数。
- [model.py:186](../standalone/topo/method/model.py#L186) `inv = np.where(live, 1./np.where(live, d, 1.), 0.)`: 活跃列使用范数的倒数，数值为零的列保持为零，例如没有独立电压观测的负荷自身支路。

### box_ls ([model.py:191](../standalone/topo/method/model.py#L191))


先求无约束最小二乘。若其解越过系数界限，或该步数值分解失败，则调用 Gurobi 求有上下界的二次规划。


- [model.py:196](../standalone/topo/method/model.py#L196) `theta = np.linalg.lstsq(A, c, rcond=None)[0]`: 先计算无约束解。
- [model.py:199](../standalone/topo/method/model.py#L199) `if theta is not None and theta.min() >= 0. and theta.max() <= ub:`: 若全部分量均满足界限，直接返回该解。
- [model.py:204](../standalone/topo/method/model.py#L204) `x = m.addMVar(A.shape[1], lb=0., ub=ub)`: 否则建立每个分量位于给定区间内的决策变量。
- [model.py:207](../standalone/topo/method/model.py#L207) `m.setObjective(res@res)`: 最小化残差向量的平方和。

### Fitter ([model.py:212](../standalone/topo/method/model.py#L212))


同一候选线路池只计算一次内积矩阵。各棵树按所用线路取出对应子矩阵拟合，并缓存已算过的结果。


### Fitter.__init__ ([model.py:215](../standalone/topo/method/model.py#L215))



- [model.py:217](../standalone/topo/method/model.py#L217) `self.extra = extra or {}          # line -> price on top of alpha (crit units), >= 0: the first solve's`: 允许为指定线路另加惩罚，默认空字典，X240 主流程首次求解也没有传入额外惩罚。
- [model.py:219](../standalone/topo/method/model.py#L219) `self.supports = canonical([*universe, *self.base])`: 汇总候选线路及默认纳入每个模型的基础集合。
- [model.py:222](../standalone/topo/method/model.py#L222) `self.G, self.b = model.gram(self.supports)`: 为所有这些组统一计算内积矩阵与右端项。

### Fitter.rss ([model.py:225](../standalone/topo/method/model.py#L225))



- [model.py:227](../standalone/topo/method/model.py#L227) `family = canonical([*family, *self.base])`: 拟合每棵树时都加入末端支路及公共干线。
- [model.py:230](../standalone/topo/method/model.py#L230) `cols = idx+[k+self.K for k in idx]`: 按电阻列在前、电抗列在后的顺序提取所需列。
- [model.py:231](../standalone/topo/method/model.py#L231) `A, c, const = factor(self.G[np.ix_(cols, cols)], self.b[cols], self.model.yy)`: 取出当前树对应的子矩阵并分解。
- [model.py:233](../standalone/topo/method/model.py#L233) `self.cache[family] = (const+float(np.sum((A@theta-c)**2)), theta)`: 缓存 RSS/σ² 和该树的阻抗估计。

### Fitter.crit ([model.py:236](../standalone/topo/method/model.py#L236))


计算内部评分，即 RSS/(σ²N) 加每条线路的基本惩罚及可选额外惩罚。乘以 N/2 即得到 H。


- [model.py:238](../standalone/topo/method/model.py#L238) `lines = sum(1 for C in family if is_line(C, self.model.leaves))`: 只对可选的内部线路计数。

## standalone/topo/method/builders.py


算法 1 的第 3 步用九种方法从观测构造初始树。一条线路得到至少三棵树的支持即可进入初始候选池。最终由模型评分、候选池求解及后续增线和换线决定保留哪些线路。


### 模块级代码 ([builders.py:1](../standalone/topo/method/builders.py#L1))



- [builders.py:28](../standalone/topo/method/builders.py#L28) `NAMES = ("rnj", "nj", "rg", "volt", "volt_m", "resid", "rrows", "upgma", "ward")`: 定义九种构造方法及其输出顺序。

### builder_trees ([builders.py:31](../standalone/topo/method/builders.py#L31))



- [builders.py:35](../standalone/topo/method/builders.py#L35) `gamma = gls_gamma(V0sq, Y)`: 与主模型使用相同的白化权重。
- [builders.py:36](../standalone/topo/method/builders.py#L36) `drop = d1(u)`: 对数据去时间均值。引入未计量负荷时，还投影掉该负荷的功率序列。
- [builders.py:38](../standalone/topo/method/builders.py#L38) `R = r_hat(Pm, Ym, gamma)`: 拟合一个对称的共享路径响应矩阵，暂时不设树结构。该构造函数中的 R 采用电压平方差的尺度，对应共享路径电阻的两倍。
- [builders.py:39](../standalone/topo/method/builders.py#L39) `shared, depth = geometry(R)`: 从矩阵估计表计间共享路径长度和每只表计到根的深度。
- [builders.py:40](../standalone/topo/method/builders.py#L40) `d = np.maximum(depth[:, None]+depth[None, :]-2*shared, 0.)[np.triu_indices(n, 1)]`: 两表之间的路径距离等于两者深度之和减去两倍共享路径长度。取非负值并只保存上三角，供聚类使用。
- [builders.py:41](../standalone/topo/method/builders.py#L41) `families = dict(rnj=rnj(shared, depth), nj=nj(shared, depth), rg=rg(shared, depth),`: 三种方法依据路径关系构树。四种方法分别按原始压降、变换后压降、星形模型残差、共享响应矩阵各行之间的相关距离聚类。其余两种分别对路径距离作平均连接聚类，以及对其平方根作 Ward 聚类。
- [builders.py:46](../standalone/topo/method/builders.py#L46) `return [lines_of(families[name], n) for name in NAMES]`: 依既定顺序返回九棵树各自的内部线路。

### d1 ([builders.py:49](../standalone/topo/method/builders.py#L49))



- [builders.py:54](../standalone/topo/method/builders.py#L54) `return lambda A: A-A.mean(0)`: 无额外负荷时，各列减去时间均值。
- [builders.py:59](../standalone/topo/method/builders.py#L59) `return lambda A: (A-A.mean(0))-U@(U.T@(A-A.mean(0)))`: 有额外负荷时，对去均值数据再剔除与该负荷有功、无功曲线同方向的成分。

### r_hat ([builders.py:63](../standalone/topo/method/builders.py#L63))


附录公式（B1）用有功变化拟合电压变化，估计对称、非负的共享路径响应矩阵。约束每个对角元素至少比本行任一非对角元素大 margin，表示到该电表的完整路径长于它与其他电表的共享路径。


- [builders.py:71](../standalone/topo/method/builders.py#L71) `F[:, jj, np.arange(k)] = Pm[:, ii]                              # entry (i, j): meter i sees p_j, meter j sees p_i`: 为表计 i、j 的共享响应构造特征，电表 j 的压降使用电表 i 的有功。
- [builders.py:72](../standalone/topo/method/builders.py#L72) `F[:, ii, np.arange(k)] = Pm[:, jj]`: 对称位置使用同一系数，电表 i 的压降也受电表 j 的有功影响。
- [builders.py:77](../standalone/topo/method/builders.py#L77) `R0[ii, jj] = R0[jj, ii] = np.linalg.lstsq(feature, target, rcond=None)[0]`: 无约束解只用于估计最小间隔的量级。
- [builders.py:79](../standalone/topo/method/builders.py#L79) `margin = 1e-6*(float(np.median(diagonal[diagonal > 0])) if (diagonal > 0).any() else max(float(R0.max()), 1e-12))`: 取典型正对角响应的百万分之一作为严格间隔。缺少正对角元素时采用代码中的替代尺度。
- [builders.py:84](../standalone/topo/method/builders.py#L84) `pairs = [(i, j) for i in range(n) for j in range(n) if i != j]           # R_ii - R_ij >= margin`: 为每一有序电表对施加对角项至少比对应非对角项大 margin 的约束。
- [builders.py:93](../standalone/topo/method/builders.py#L93) `m.setMObjective(.25*(H+H.T), -A.T@b, .5*float(b@b), sense=gp.GRB.MINIMIZE)   # 0.5 ||A v - b||^2`: 二次目标等价于残差平方和的一半。
- [builders.py:96](../standalone/topo/method/builders.py#L96) `raise RuntimeError(f"R-hat QP ended with status {m.Status}")`: 只接受求解器的 OPTIMAL 或 SUBOPTIMAL 状态，其他状态抛出异常。
- [builders.py:104](../standalone/topo/method/builders.py#L104) `np.fill_diagonal(R, np.maximum(np.diag(R), off.max(1)+margin))`: 求解后按行校正对角项，使其满足上述最小间隔。

### geometry ([builders.py:108](../standalone/topo/method/builders.py#L108))



- [builders.py:111](../standalone/topo/method/builders.py#L111) `shared = R/max(float(d[d > 0].mean()) if (d > 0).any() else 1., 1e-12)`: 用正路径距离的均值归一化共享响应，以便不同树构造方法使用同一尺度。
- [builders.py:113](../standalone/topo/method/builders.py#L113) `depth = np.maximum(0., np.diag(shared))`: 归一化矩阵的非负对角项给出各表计到根的深度。
- [builders.py:114](../standalone/topo/method/builders.py#L114) `return np.minimum(shared, np.minimum(depth[:, None], depth[None, :])), depth`: 两表的共享路径上限取两者深度的较小值。

### tree_family ([builders.py:118](../standalone/topo/method/builders.py#L118))


把带权边列表转换为下游叶节点集合。根编号为 −1，表计编号为 0 至 n−1，其余隐藏节点的编号小于 −1。


- [builders.py:128](../standalone/topo/method/builders.py#L128) `support = {node} if 0 <= node < n else set()`: 自底向上汇集每个节点下方的表计。
- [builders.py:132](../standalone/topo/method/builders.py#L132) `if node != -1 and support and (0 <= node < n or 0 <= parent < n or length > threshold):`: 与表计相连的边直接纳入判断，其余内部边需要长度超过阈值才记录其下游集合。
- [builders.py:136](../standalone/topo/method/builders.py#L136) `raise RuntimeError("the tree does not reach every meter")`: 如果树没有覆盖所有表计，抛出异常。

### rnj ([builders.py:140](../standalone/topo/method/builders.py#L140))


递归邻接法（RNJ）反复合并共享路径最长的一对节点，把与该对共享同样长路径的节点一并合入。新节点与其他节点之间的共享路径由组内成员的中位数估算。


- [builders.py:150](../standalone/topo/method/builders.py#L150) `a, b = max(combinations(active, 2), key=lambda pair: (get(*pair), tuple(-v for v in sorted(pair))))`: 选共享路径最长的一对，长度相同时按节点编号打破平局。
- [builders.py:151](../standalone/topo/method/builders.py#L151) `if get(a, b) <= 0.:`: 当剩余节点间的最长共享路径也不大于零，把它们连接到根。
- [builders.py:156](../standalone/topo/method/builders.py#L156) `group = [a, b]+[x for x in active if x not in (a, b) and top-min(get(a, x), get(b, x)) <= 0.]`: 加入同这两个节点均共享整段路径的其他节点。
- [builders.py:161](../standalone/topo/method/builders.py#L161) `values[key(hidden, x)] = float(np.clip(np.median([get(g, x) for g in group]), 0., min(top, depths[x])))`: 取组内各成员与节点 x 的共享路径中位数，并限制在可行的深度范围内。

### nj ([builders.py:168](../standalone/topo/method/builders.py#L168))


邻接法（NJ）从路径距离构树，使用 Saitou–Nei 的 Q 准则。把 PCC 加为观测节点 −1，使返回的树可以变压器为根。


- [builders.py:175](../standalone/topo/method/builders.py#L175) `D[0, 1:] = D[1:, 0] = depth`: PCC 到每个表计的距离等于该表计的深度。
- [builders.py:182](../standalone/topo/method/builders.py#L182) `a, b = min(combinations(active, 2), key=lambda p: ((count-2)*dist(*p)-total[p[0]]-total[p[1]], key(*p)))`: 根据节点间距离和各自到其余节点的距离总和，选取 Q 值最小的一对。
- [builders.py:184](../standalone/topo/method/builders.py#L184) `limb = .5*gap+(total[a]-total[b])/(2*(count-2))`: 计算从新父节点到 a 的分支长度，再由两表间距离求出到 b 的长度。
- [builders.py:188](../standalone/topo/method/builders.py#L188) `values[key(hidden, x)] = .5*(dist(a, x)+dist(b, x)-gap)`: 更新新父节点到其余活动节点的距离。

### rg ([builders.py:194](../standalone/topo/method/builders.py#L194))


递归分组法（RG）从到第三节点的距离差识别父子或同父关系。若没有已有节点可充当全组的父节点，就添加隐藏父节点并更新距离，再重复分组。


- [builders.py:217](../standalone/topo/method/builders.py#L217) `phi = D[:, None, :]-D[None, :, :]                           # phi[a, b, k] = d(a, k) - d(b, k)`: 对节点 a、b，计算其到第三节点 k 的距离差 d(a,k)−d(b,k)。
- [builders.py:222](../standalone/topo/method/builders.py#L222) `spread = np.nanmax(phi, axis=2)-np.nanmin(phi, axis=2)`: 若差值随有效的 k 几乎不变，a、b 可作为同父候选。
- [builders.py:223](../standalone/topo/method/builders.py#L223) `is_parent = np.nanmax(np.abs(phi-D[:, :, None]), axis=2) <= eps   # [a, b]: b is the parent of leaf a`: 若每个有效 k 的距离差在容差内都等于 d(a,b)，可把 b 视作 a 的父节点。
- [builders.py:226](../standalone/topo/method/builders.py#L226) `if not related.any():`: 若本轮没有识别到关联，选最接近同父关系的一对继续合并。
- [builders.py:237](../standalone/topo/method/builders.py#L237) `root[find(a)] = find(b)`: 通过并查集合并找到的关联，得到各个组。
- [builders.py:246](../standalone/topo/method/builders.py#L246) `parent = next((p for p in members if all(is_parent[i, p] for i in members if i != p)), None)`: 搜索能同时作为组内其余成员父节点的已有节点。
- [builders.py:258](../standalone/topo/method/builders.py#L258) `limbs.append(.5*(D[i, j]+(float(np.mean(D[i, ks]-D[j, ks])) if ks else 0.)))`: 若需新增隐藏父节点，根据组内外距离估计每个成员的分支长度。
- [builders.py:272](../standalone/topo/method/builders.py#L272) `setd(h, x, max(0., float(value)))`: 更新隐藏节点到其余活动节点的距离，并取非负值。

### corr_distance ([builders.py:280](../standalone/topo/method/builders.py#L280))



- [builders.py:286](../standalone/topo/method/builders.py#L286) `C[np.ix_(ok, ok)] = np.corrcoef(M[:, ok], rowvar=False)`: 对有变化的表计列计算相关系数，常数列与其他列的相关值保留为零。
- [builders.py:288](../standalone/topo/method/builders.py#L288) `return np.clip(1.-C, 0., 2.)[np.triu_indices(M.shape[1], 1)]`: 以 1 减相关系数作为距离，限制在 [0,2] 并提取上三角。

### hierarchy ([builders.py:291](../standalone/topo/method/builders.py#L291))



- [builders.py:293](../standalone/topo/method/builders.py#L293) `Z = linkage(np.clip(np.nan_to_num(dist, nan=1.), 0., None), method=method)`: 按指定连接准则调用 SciPy 的凝聚层次聚类。
- [builders.py:298](../standalone/topo/method/builders.py#L298) `if 1 < len(merged) < n:`: 聚类过程中，包含 2 至 n−1 只表计的合并组可作为候选线路。

### star_residual ([builders.py:303](../standalone/topo/method/builders.py#L303))


星形模型只含末端支路与公共干线。若若干表计还共享未建模的线路，它们的电压残差可能相关，构造器用这种相关性提出线路。


- [builders.py:313](../standalone/topo/method/builders.py#L313) `return (Ym.ravel()-F@box_ls(F, Ym.ravel())).reshape(T, n)`: 对星形模型有界拟合，返回各时刻、各表计的残差。

## standalone/topo/method/miqp.py


树混合整数二次规划（树 MIQP）在指定候选池内选择线路，使 crit 尽量小。每条候选线配一个二元变量，只有被选线路才可有非零阻抗，交叉线路互斥。首次选树限时 900 秒，迭代中重新选线限时 60 秒。正式柜线证书另由节点 MIQP 和单表移动检验给出。


### scaled_factor ([miqp.py:26](../standalone/topo/method/miqp.py#L26))



- [miqp.py:28](../standalone/topo/method/miqp.py#L28) `return factor_scaled(*model.gram(supports), model.yy)`: 在缩放后的系数上形成拟合的低维矩阵。

### response_bounds ([miqp.py:31](../standalone/topo/method/miqp.py#L31))


已知一棵树达到某一评分时，可对各电表路径电阻之和及电抗之和分别求上界。做法是放宽选线约束，在残差允许范围内最大化路径系数和。这些界用于缩小 MIQP 的搜索空间，并保留评分达到目标的树。


- [miqp.py:40](../standalone/topo/method/miqp.py#L40) `rhs = model.N*level-const`: 利用线路惩罚非负，将评分上限转成残差预算。
- [miqp.py:42](../standalone/topo/method/miqp.py#L42) `if rhs < -roundoff:`: 若预算低于零且超出舍入容差，返回空值，表示这一收紧过程无法给出可用的路径界。
- [miqp.py:55](../standalone/topo/method/miqp.py#L55) `m.addConstr(res@res <= rhs)`: 用凸二次约束将残差平方和限制在预算以内。
- [miqp.py:63](../standalone/topo/method/miqp.py#L63) `m.setObjective(gp.quicksum(inv[k]*phi[k] for k in ks), gp.GRB.MAXIMIZE)`: 分别最大化表计 i 到根路径上电阻之和及电抗之和。
- [miqp.py:74](../standalone/topo/method/miqp.py#L74) `out[block, i] = min(out[block, i], 1.05*upper+1e-9)`: 将有效上界放宽 5% 并加微小余量，再与已有上界取较小值。

### _pool_claim ([miqp.py:78](../standalone/topo/method/miqp.py#L78))


将受限模型返回的界转换为对原候选池有效的界。若求解器声称的界与已知可行树矛盾，则标为数值异常，停止使用该界。


- [miqp.py:90](../standalone/topo/method/miqp.py#L90) `bound_conflict = raw_bound is not None and known_in_scope and raw_bound > known+1e-5*(1.+abs(known))`: 检查求解器下界是否超过适用范围内已知可行值及其数值容差。
- [miqp.py:92](../standalone/topo/method/miqp.py#L92) `return gp.GRB.NUMERIC, None, False`: 冲突时报告 NUMERIC，清空下界和阈值排除标记。
- [miqp.py:101](../standalone/topo/method/miqp.py#L101) `excluded = cutoff_limit is not None and bound is not None and bound >= cutoff_limit`: 有效下界达到带数值余量的阈值时，可以排除候选池内低于原阈值的树。

### tree_miqp ([miqp.py:105](../standalone/topo/method/miqp.py#L105))



- [miqp.py:121](../standalone/topo/method/miqp.py#L121) `lines = list(lines_of(pool, leaves))`: 每条候选线路对应一个二元选择变量。
- [miqp.py:126](../standalone/topo/method/miqp.py#L126) `A, c, const, d = scaled_factor(model, supports)`: 用缩放系数把全部候选列的归一化残差表示为小规模平方项加常数。
- [miqp.py:133](../standalone/topo/method/miqp.py#L133) `chosen = set(lines_of(warm, leaves)) & set(lines)`: 初始可行树取给定树与候选池的交集，重新拟合其参数，检查线路相容及必选条件后记录可行上界。
- [miqp.py:143](../standalone/topo/method/miqp.py#L143) `sums = response_bounds(model, supports, A, c, const, d, level, .25*seconds)`: 给路径界计算分配至多约四分之一求解预算。
- [miqp.py:165](../standalone/topo/method/miqp.py#L165) `m.addConstr(phi[pos[C]] <= ub[pos[C]]*v)`: 用阻抗上限和二元选择变量联立约束。未选择时，电阻和电抗均须为零。
- [miqp.py:169](../standalone/topo/method/miqp.py#L169) `m.addConstr(on[C]+on[D] <= 1)`: 对每一对交叉线路加互斥约束，使所选线路可以同时出现在一棵树中。
- [miqp.py:173](../standalone/topo/method/miqp.py#L173) `m.addConstr(gp.quicksum(inside) <= len(W)-2)`: 包含 k 个叶节点的集合，其内部至多含 k−2 条严格内含的非平凡线路。用此约束加强松弛。
- [miqp.py:175](../standalone/topo/method/miqp.py#L175) `m.addConstr(gp.quicksum(on[C] for C in group if C in on) >= 1)`: 调用者提供必选组时，每组至少一条线须入选。X240 常规选树未传入必选组。
- [miqp.py:185](../standalone/topo/method/miqp.py#L185) `m.setObjective((res@res+const)/model.N+gp.quicksum((model.alpha+extra.get(C, 0.))*v for C, v in on.items()))`: 最小化归一化残差与各条已选线路的基本惩罚和可选附加惩罚之和。
- [miqp.py:194](../standalone/topo/method/miqp.py#L194) `found, status = m.SolCount > 0, int(m.Status)`: 记录是否得到可行解及停止状态。达到时限时，已有解与下界之间可能仍有差距。
- [miqp.py:201](../standalone/topo/method/miqp.py#L201) `status, bound, excluded = _pool_claim(status, bound, known, protected, cutoff_limit)`: 根据已知可行值和受保护的评分范围复核下界。
- [miqp.py:204](../standalone/topo/method/miqp.py#L204) `family=canonical([*basis(leaves), *(C for C in lines if on[C].X > .5)]) if found else None,`: 存在可行解时，返回基础集合与已选候选线组成的树。

## standalone/topo/method/search.py


这一模块实现局部搜索、新增线路和换线。有 3 至 9 个直接子节点时，逐一枚举由部分子节点组成的新线。超过 9 个时，通过节点 MIQP 搜索一个并集。研究版的 XG 用贪心替代宽节点求解，SB 跳过宽节点，X0 取消宽节点额外惩罚。X240、S、XC 的节点求解时限分别为 240、60、3600 秒。


### 模块级代码 ([search.py:1](../standalone/topo/method/search.py#L1))



- [search.py:21](../standalone/topo/method/search.py#L21) `PRICING_TOL = 1e-7     # absolute improvement in crit; H improves by N/2 times this amount`: crit 的下降须超过 10⁻⁷ 才计为改进，换算成 H 单位需乘 N/2。
- [search.py:22](../standalone/topo/method/search.py#L22) `THREADS = 1            # Gurobi threads per node MIQP (identify and main_cases.one set it from Settings.node_threads)`: 每次节点 MIQP 默认用一个 Gurobi 线程。
- [search.py:23](../standalone/topo/method/search.py#L23) `SOLVES = []            # every node MIQP of this process: (children, seconds, status, relative gap), for the rows;`: 逐次记录节点子节点数、求解时间、停止状态和间隙，供研究版 E3 统计。

### _record ([search.py:28](../standalone/topo/method/search.py#L28))



- [search.py:36](../standalone/topo/method/search.py#L36) `SOLVES.append((c, round(float(m.Runtime), 1), int(m.Status), None if gap is None else round(gap, 6)))`: 状态 2 表示在规定容差内达到最优，状态 9 表示达到时限。同时记录可用的求解间隙。

### _params ([search.py:39](../standalone/topo/method/search.py#L39))



- [search.py:41](../standalone/topo/method/search.py#L41) `for key, value in dict(Threads=THREADS, TimeLimit=max(.01, seconds), MIPGap=1e-4, Seed=seed).items():`: 设置线程数、时间上限、相对间隙 10⁻⁴ 和随机种子。受时限约束的运行仍可能随计算负载返回不同解。

### local_search ([search.py:48](../standalone/topo/method/search.py#L48))


在固定候选池内，每次选择评分下降最多的单步操作。可以删一条线，也可以加入一条线并删去所有与它交叉的线，从而保持树结构。


- [search.py:54](../standalone/topo/method/search.py#L54) `S = frozenset(C for C in start if C in crosses)`: 初始树仅保留候选池中的线路。
- [search.py:59](../standalone/topo/method/search.py#L59) `T = S-{C} if C in S else (S-crosses[C]) | {C}`: 构造针对线路 C 的候选操作，已有则删去，未有则在消除冲突后加入。
- [search.py:62](../standalone/topo/method/search.py#L62) `if value < move_value:`: 保存本轮使评分下降最多的操作。
- [search.py:66](../standalone/topo/method/search.py#L66) `if move is None:`: 一整轮没有改善时，当前树对这些局部操作已经稳定。

### columns ([search.py:72](../standalone/topo/method/search.py#L72))



- [search.py:81](../standalone/topo/method/search.py#L81) `return np.column_stack(cols["p"]+cols["q"])/np.sqrt(model.sigma2)`: 为节点 MIQP 显式构造经过白化并除以噪声标准差的设计矩阵，电阻列在前，电抗列在后。

### node_miqp ([search.py:84](../standalone/topo/method/search.py#L84))


公式（10）在一个节点上搜索一条新线，并同步重估原树各线路的阻抗。二元量 z 表示是否选入各子节点。设计矩阵中出现阻抗乘以两个选择变量的项。对有界阻抗和二元变量可用线性不等式准确表示这些乘积。求解达到时限时，仍需看该节点子问题的界。


- [search.py:99](../standalone/topo/method/search.py#L99) `pairs = [(a, b) for a in range(c) for b in range(a, c)]`: 为每对子节点（包括其自身）建立乘积列，有功和无功各一套。
- [search.py:105](../standalone/topo/method/search.py#L105) `X[:, meters[a]] += 2*model.flow(kids[b], which)[:, None]          # 2 P r, 2 Q x (as Model.gram)`: 子节点 a 下的电表受到子节点 b 下游功率的影响。a、b 不同时还要补上反向项。
- [search.py:110](../standalone/topo/method/search.py#L110) `F = np.column_stack([columns(model, family), *new["p"], *new["q"]])`: 拼接原树的设计矩阵及新增的两组乘积列。
- [search.py:121](../standalone/topo/method/search.py#L121) `m.addConstr(z.sum() >= 2)`: 新线至少要连接两个子节点。
- [search.py:122](../standalone/topo/method/search.py#L122) `m.addConstr(z.sum() <= c-1)`: 至多选 c−1 个，避免与父节点的全部集合重复。
- [search.py:125](../standalone/topo/method/search.py#L125) `m.addConstr(gp.quicksum(1-z[a] for a in E)+gp.quicksum(z[a] for a in range(c) if a not in E) >= 1)`: 对要排除的每一个并集，要求至少在一个子节点的选择上有所不同。柜线替代检验用它排除原线路。
- [search.py:127](../standalone/topo/method/search.py#L127) `z.Start = np.array([1. if a in set(start) else 0. for a in range(c)])`: 以给定并集初始化二元变量。它不改变模型的可行域，在限时求解中可能影响返回的解。
- [search.py:130](../standalone/topo/method/search.py#L130) `m.addConstr(w[k] <= s*coef)`: 乘积变量不超过按列尺度 s 缩放后的线路阻抗，其余上界保证未选中时乘积为零。
- [search.py:136](../standalone/topo/method/search.py#L136) `m.addConstr(w[k] >= s*coef-s*BOUND*(2-z[a]-z[b]))`: 当两个子节点都入选时，下界与阻抗上界相合，使该变量等于缩放后的阻抗。
- [search.py:140](../standalone/topo/method/search.py#L140) `m.setObjective((res@res+const)/model.N+model.alpha*(lines+1))`: 目标包含拟合残差与原有内部线路数加一所对应的基本惩罚。
- [search.py:146](../standalone/topo/method/search.py#L146) `line = tuple(sorted(i for a in range(c) if z.X[a] > .5 for i in kids[a]))`: 从可行解中选出的子节点还原整条线包含的叶节点。
- [search.py:153](../standalone/topo/method/search.py#L153) `raw_bound = float(m.ObjBound)`: 需要求界时，在允许的停止状态下读取有限的求解器下界，后续可用于排除该节点的单线改进。

### node_miqp_multi ([search.py:161](../standalone/topo/method/search.py#L161))


在同一节点联合搜索最多两条互不相交的新线，可发现只在共同加入时才有收益的组合。这个函数保留用于研究版 SP，X240 中 node_pairs 关闭。


- [search.py:202](../standalone/topo/method/search.py#L202) `m.addConstr(z[:, a].sum() <= 1)                                  # disjoint lines`: 每个子节点至多属于其中一条新线，使新线互不相交。
- [search.py:209](../standalone/topo/method/search.py#L209) `m.addConstr(used[l] <= used[l-1])`: 只有使用第一条线才可使用第二条，减少交换编号导致的等价解。
- [search.py:233](../standalone/topo/method/search.py#L233) `m.setObjective((res@res+const)/model.N+model.alpha*(old+used.sum())+extra*used.sum())`: 每一条实际使用的新线都支付基本惩罚及适用的额外惩罚。

### node_price ([search.py:253](../standalone/topo/method/search.py#L253))


宽节点有 c 个子节点时，可选并集数为 2^c−c−2。为反映从大量并集中挑选的代价，X240 在增线比较时额外扣除 γ ln(2^c−c−2) 个 H 单位，γ=0.5。研究版 X0 把 γ 设为零。


- [search.py:259](../standalone/topo/method/search.py#L259) `return gamma*math.log(2**c-c-2)/(model.N/2)`: 除以 N/2，将额外惩罚换算为 crit 单位。

### greedy_union ([search.py:262](../standalone/topo/method/search.py#L262))


宽节点的贪心搜索从评分最好的一对子节点或给定并集开始，每次试加或删一个子节点。X240 用它提供节点 MIQP 的初值。研究版 XG 直接采用贪心结果。该步骤只产生候选解。


- [search.py:281](../standalone/topo/method/search.py#L281) `S, value = best_of([frozenset(start)]) if start else best_of([frozenset(p) for p in combinations(range(d), 2)])`: 有初始并集时从它出发，否则比较所有两子节点并集，选评分最低者。
- [search.py:283](../standalone/topo/method/search.py#L283) `T, v = best_of([S ^ {a} for a in range(d)])`: 枚举所有只改变一个子节点归属的并集。
- [search.py:284](../standalone/topo/method/search.py#L284) `if T is None or v >= value-PRICING_TOL:`: 所有可行单步变化都无法达到改进阈值时停止。

### best_addition ([search.py:290](../standalone/topo/method/search.py#L290))


遍历含至少三个直接子节点的位置，寻找扣除相应惩罚后最有利的单线添加，同时标明是否仍有未排除的节点。有时限的宽节点求解可能只返回已找到的候选。


- [search.py:305](../standalone/topo/method/search.py#L305) `current = Fitter(model, family).crit(tree)`: 计算添加新线前当前树的 crit。
- [search.py:309](../standalone/topo/method/search.py#L309) `for node, kids in children(family, leaves).items():`: 按节点遍历其直接子节点。
- [search.py:314](../standalone/topo/method/search.py#L314) `extra = node_price(model, len(kids), node_gamma) if len(kids) > max_children else 0.`: 只对超过 K 个子节点的位置计算宽节点额外惩罚。
- [search.py:315](../standalone/topo/method/search.py#L315) `if len(kids) > max_children and wide_greedy:       # the greedy baseline: no bound, never proved`: 研究版 XG 在宽节点采用贪心并集，这一分支不产生最优界。
- [search.py:329](../standalone/topo/method/search.py#L329) `if not wide_node_miqp:`: 研究版 SB 跳过宽节点，因此无法据此排除该处的改进。
- [search.py:335](../standalone/topo/method/search.py#L335) `if node_warm:`: 启用热启动时，先用贪心搜索提供一个并集。
- [search.py:338](../standalone/topo/method/search.py#L338) `line, _, status, bound = node_miqp(model, tree, kids, node_seconds, return_bound=True, start=start)`: 用节点 MIQP 搜索单条新线，并请求返回状态和下界。X240 的该项限时为 240 秒。
- [search.py:345](../standalone/topo/method/search.py#L345) `upper = min(upper, value)`: 用已找到的并集更新可行上界。重新拟合后的降分还须超过宽节点额外惩罚及数值容差，才能接受该线。
- [search.py:358](../standalone/topo/method/search.py#L358) `if bound is not None and bound > upper+PRICING_TOL:`: 下界高于已知可行上界且超过容差时，按数值异常处理。
- [search.py:362](../standalone/topo/method/search.py#L362) `ruled_out = bound is not None and bound >= current-extra-PRICING_TOL and not improves`: 若有效下界已足以排除超过阈值的改进，可判定该节点没有值得加入的单线。
- [search.py:368](../standalone/topo/method/search.py#L368) `new = [U for U in unions(kids) if U not in set(family)]`: 至多 9 个子节点时，在这里枚举新并集，默认每 200 个一批构造拟合器。
- [search.py:377](../standalone/topo/method/search.py#L377) `info.update(gain=gain, pair=pair, certified=best is None and info["unproved"] == 0)`: 所有节点都已排除且本轮没有获利的新线时，标记单线增补搜索完成。结论针对当前树和所用惩罚。

### node_swap ([search.py:381](../standalone/topo/method/search.py#L381))


换线时从大到小暂时移去一条线，再从暴露出的父节点子树中选一个并集替换它。一换一保持基本线路惩罚不变，只有 crit 下降才换。例如可以纠正多纳入一个侧支的线路。研究版 XW 关闭换线。


- [search.py:400](../standalone/topo/method/search.py#L400) `parent = min((v for v in family if set(L) < set(v)), key=len)`: 在移除旧线的树中，取严格包含旧线的最小组为父节点。
- [search.py:401](../standalone/topo/method/search.py#L401) `kids = children(family, leaves)[parent]`: 重新计算其直接子节点，其中包括原先位于旧线下的子组。
- [search.py:412](../standalone/topo/method/search.py#L412) `line, _, _ = node_miqp(model, rest, kids, node_seconds, start=start)`: 父节点较宽时，用旧线对应的并集初始化节点 MIQP。
- [search.py:417](../standalone/topo/method/search.py#L417) `candidates, by = unions(kids), "enumeration"`: 子节点数不超过阈值时，枚举全部可替代并集。
- [search.py:424](../standalone/topo/method/search.py#L424) `if v < value-PRICING_TOL:`: 候选替代必须比已找到的最好方案进一步降低 crit 并超过容差。
- [search.py:428](../standalone/topo/method/search.py#L428) `info["swaps"].append(dict(old=list(L), new=list(best), gain=current-value, children=len(kids), by=by))`: 记录旧线、新线、实际降分、子节点数及求解方式。

## standalone/topo/method/identify.py


这里保留了研究版识别算法的主要计算。独立入口 alg1.py 逐步调用 solve、price、swaps 和负荷相关函数。等价性检查第 6 项把结果与本模块 identify 加后处理所得结果比较。模块开头部分文件名属于研究版。


### 模块级代码 ([identify.py:1](../standalone/topo/method/identify.py#L1))



- [identify.py:21](../standalone/topo/method/identify.py#L21) `os.environ.setdefault(_v, "1")`: 尝试把底层线性代数库设为单线程。如果启动环境已设置相应变量，则沿用已有值。

### Settings ([identify.py:40](../standalone/topo/method/identify.py#L40))


独立版采用研究版 X240 的设置。首次候选线至少 3 票，首次树 MIQP 限时 900 秒，每个宽节点 240 秒，每轮重选 60 秒。最多 8 轮，开启贪心初值、重选和换线。研究版 E2 的开关还可分别改变贪心、票数、重选、换线、后处理、删线门槛和宽节点惩罚。独立版将若干开关在生成时固定，切换这些实验应使用研究版入口。


- [identify.py:44](../standalone/topo/method/identify.py#L44) `m: float = 4.6               # margin for labels and anchors in score units`: 普通线路判定使用 H 单位的门槛 m=4.6。未计量负荷的位置使用更高的 m+ln(50) 门槛。
- [identify.py:45](../standalone/topo/method/identify.py#L45) `K: int = 9                   # nodes with at most K units (children in pricing) are searched by all their unions;`: 至多 9 个子节点时枚举并集，超过 9 个用节点 MIQP。
- [identify.py:48](../standalone/topo/method/identify.py#L48) `large_n: int = 35            # beyond this many meters the time limits are doubled`: 表计数超过 35 时选 long_seconds。X240 对大、小算例均将每轮重选设为 60 秒。
- [identify.py:55](../standalone/topo/method/identify.py#L55) `repairs: int = 10            # lines added by pricing per round`: X240 每轮最多生成 10 条新线。
- [identify.py:67](../standalone/topo/method/identify.py#L67) `swap_passes: int = 3         # swap passes per round at most (each pass visits every line once)`: 每轮最多进行三遍换线。

### with_load ([identify.py:116](../standalone/topo/method/identify.py#L116))


当未计量负荷作为新叶建模时，每个电表组同时提供含负荷与不含负荷两种候选。还允许负荷与单只表计共享末端支路，或在 PCC 侧与全部电表的公共干线分开。


- [identify.py:121](../standalone/topo/method/identify.py#L121) `out += [tuple(M), (*M, n)]`: 对同一电表组同时加入不带和带编号 n 的两种候选。
- [identify.py:122](../standalone/topo/method/identify.py#L122) `out += [(i, n) for i in range(n)]`: 为每只表计加入它与负荷叶共享线路的候选。

### load_options ([identify.py:126](../standalone/topo/method/identify.py#L126))



- [identify.py:131](../standalone/topo/method/identify.py#L131) `options.append((D, lines_of([(*C, n) if D is not None and set(D) <= set(C) else C for C in meter_tree], n+1)))`: 负荷接在线路 D 下方时，将负荷叶加入 D 及包含它的每条线路。若 D 为空，则所有现有内部线路均不含负荷。
- [identify.py:132](../standalone/topo/method/identify.py#L132) `options.append(("pcc", lines_of([*meter_tree, tuple(range(n))], n+1)))`: 增加全部表计位于同一干线、额外负荷接在 PCC 侧的选择。

### place_load ([identify.py:136](../standalone/topo/method/identify.py#L136))



- [identify.py:140](../standalone/topo/method/identify.py#L140) `return min(((o, fit.crit(o)) for _, o in options), key=lambda x: x[1])`: 重新拟合各位置，取 crit 最小的一项作为这棵初始树的负荷位置。

### solve ([identify.py:144](../standalone/topo/method/identify.py#L144))


先从没有内部线路的树和每个给定初值进行有时限的局部搜索，再从最好的结果继续到局部稳定，以它的树和参数启动候选池 MIQP。最后保留评分最低的可行树，并用可行值核对求解器下界。


- [identify.py:155](../standalone/topo/method/identify.py#L155) `per = st.start_seconds*(1 if model.n <= st.large_n else 2)`: 每个初值的搜索预算在至多 35 只表计时为 5 秒，超过 35 只时为 10 秒。
- [identify.py:158](../standalone/topo/method/identify.py#L158) `chosen, value = local_search(fitter, crosses, min(tried, key=lambda x: x[1])[0], math.inf, require)`: 从当前最优初值继续搜索，直至所有允许的单步操作均无法改善。
- [identify.py:160](../standalone/topo/method/identify.py#L160) `r = tree_miqp(model, lines, seconds, require=require, seed=st.seed, warm=chosen, known=value,`: 从局部搜索得到的可行树启动树 MIQP，首次限时 900 秒，迭代重选限时 60 秒。
- [identify.py:168](../standalone/topo/method/identify.py#L168) `if found_value < value:`: 求解器给出更低评分时，从该树再做局部搜索。
- [identify.py:171](../standalone/topo/method/identify.py#L171) `status, bound = gp.GRB.NUMERIC, None       # the claimed optimum is improved by one move`: 若求解器声称最优而局部搜索仍能明显改善，记录数值异常并撤销下界。
- [identify.py:178](../standalone/topo/method/identify.py#L178) `closed = status in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT) and bound is not None and value-bound <= tolerance`: 只有求解器状态允许、有有效下界，且可行值与下界之差在设定容差内，才标记本候选池的间隙已闭合。

### price ([identify.py:186](../standalone/topo/method/identify.py#L186))


每次加入一条在当前树上有净收益的新线，再重新扫描节点，一轮最多 10 条。只要有新增线路，就在本轮起始线路与新线的并集上重新选树，可删去已被其他线路替代的旧线。研究版 XN 跳过重选。


- [identify.py:192](../standalone/topo/method/identify.py#L192) `scan = lambda T: best_addition(model, T, st.K, st.node_seconds, wide_node_miqp=st.wide_node_miqp,`: 使用当前节点规模阈值、时限和宽节点设置扫描一次候选增线。
- [identify.py:197](../standalone/topo/method/identify.py#L197) `while best is not None and len(added) < st.repairs:`: 仍找到改进且未达到条数上限时，重复增线。
- [identify.py:205](../standalone/topo/method/identify.py#L205) `again, re_solve = solve(model, [*universe, *tree], [frozenset(tree)], seconds, st, require)`: 调用树求解器，在本轮的候选范围内重选线路。
- [identify.py:208](../standalone/topo/method/identify.py#L208) `if fit.crit(again) < fit.crit(tree)-1e-12:`: 重选结果比当前增线后的树评分更低并超过数值余量时才采用。

### swaps ([identify.py:215](../standalone/topo/method/identify.py#L215))



- [identify.py:220](../standalone/topo/method/identify.py#L220) `for passes in range(1, st.swap_passes+1):`: 一轮至多调用三遍节点换线，一遍没有换线则提前结束。

### evidence ([identify.py:230](../standalone/topo/method/identify.py#L230))


公式（12）比较无负荷模型和有负荷模型在各自候选池内可达的最低 H。两次限时求解给出点估计和可用时的界。独立版在启用负荷时额外计算并报告，结果不参与选树。研究版 X240 行默认跳过这两次求解。


- [identify.py:236](../standalone/topo/method/identify.py#L236) `off = model.without_load()`: 固定原数据和噪声方差，把额外负荷功率设为零。
- [identify.py:239](../standalone/topo/method/identify.py#L239) `tree0, info0 = solve(off, meter_pool, [frozenset(meter_tree)], seconds, st)`: 在电表组候选池内求无负荷树，记录已找到的可行值及可用下界。
- [identify.py:240](../standalone/topo/method/identify.py#L240) `_, info1 = solve(model, pool, [frozenset(tree)], seconds, st)`: 在含负荷叶的候选池内求有负荷树，记录同类数值。
- [identify.py:244](../standalone/topo/method/identify.py#L244) `return dict(estimate=half*(U0-U1), lower=None if L0 is None else half*(L0-U1),`: 用两个可行值之差估计评分收益。以 0、1 表示无负荷和有负荷，上下界为 L₀−U₁ 与 U₀−L₁，再乘 N/2 转成 H 单位。相应求解器下界缺失时该端返回空值。

### identify ([identify.py:250](../standalone/topo/method/identify.py#L250))


研究版用 identify 执行初选与迭代，再由调用者完成根节点换线、局部精修和删线等后处理。独立入口逐步实现这条路径。等价性检查第 6 项比较的是小算例的最终线路集合和迭代轮数。


- [identify.py:267](../standalone/topo/method/identify.py#L267) `if Ppcc is not None:                                                     # line 1: the gate`: 若提供 PCC 功率观测，先做功率平衡，再决定是否使用额外负荷叶。
- [identify.py:273](../standalone/topo/method/identify.py#L273) `model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)                     # line 2`: 使用负荷判断和评分参数构造 Model。
- [identify.py:279](../standalone/topo/method/identify.py#L279) `trees = builder_trees(P, Q, Y, V0sq, u)                                  # line 3`: 由九种构造方法产生九棵候选树。
- [identify.py:282](../standalone/topo/method/identify.py#L282) `votes = Counter(C for t in trees for C in set(canonical(t)))`: 每棵树对同一电表分组最多贡献一票。
- [identify.py:283](../standalone/topo/method/identify.py#L283) `groupings = canonical(C for C in groupings if votes[C] >= st.first_votes)`: 保留票数达到门槛的线路，X240 要求 3 票，研究版 X1 要求 1 票。
- [identify.py:286](../standalone/topo/method/identify.py#L286) `starts = [frozenset(place_load(model, t)[0]) for t in trees]`: 启用负荷时，先在每棵构造树上选择评分最低的候选位置作为初值。
- [identify.py:292](../standalone/topo/method/identify.py#L292) `tree, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)   # lines 5-6`: 用去重后的初始树集合求第一棵树。X240 为这次候选池 MIQP 分配 900 秒。
- [identify.py:296](../standalone/topo/method/identify.py#L296) `tree, pool, rounds, stop = passes(model, tree, pool, st, say)            # lines 7-14`: 调用迭代搜索，返回更新后的树、累计候选池、各轮记录及停止原因。
- [identify.py:304](../standalone/topo/method/identify.py#L304) `out["path"] = [list(tuple(i for i in C if i < n)) for C in sorted(tree, key=len, reverse=True) if n in C]`: 提取所有包含额外负荷的线路，剔除编号 n 后按范围从大到小给出电表分组，表示从上游到下游的路径。

### passes ([identify.py:310](../standalone/topo/method/identify.py#L310))


每轮先生成线路并重选，再进行换线。若一整轮前后树相同就停止，X240 最多 8 轮。


- [identify.py:321](../standalone/topo/method/identify.py#L321) `tree, pinfo = price(model, tree, start_lines, [], seconds, st)       # generation, then the selection`: 传给重选的初始范围是本轮开始时树上的线路，price 执行时再加入本轮生成的线路。
- [identify.py:326](../standalone/topo/method/identify.py#L326) `tree, record["swap"] = swaps(model, tree, [], st)`: 对增线和重选后的树执行换线，并记录变化。
- [identify.py:338](../standalone/topo/method/identify.py#L338) `if set(canonical(tree)) == round_start:`: 与轮初的规范化线路集合相同时，报告稳定并退出。

### place_costs ([identify.py:345](../standalone/topo/method/identify.py#L345))



- [identify.py:350](../standalone/topo/method/identify.py#L350) `return [(model.N/2*(c-costs[0][0]), D, o) for c, D, o in costs]`: 对每个候选负荷位置，返回相对评分最好位置的 H 差值、位置标记及对应树。

## standalone/topo/runs/node_study.py


这里把已知馈线转换成识别算法实际能读到的小时数据。主算例 `main_cases.Case` 提供网络和实测居民负荷曲线，`Simulator` 计算潮流并加入表计误差。同一算例中，每个小时使用固定的噪声随机流，可以在相同噪声下比较有、无探测订单的两次运行。本模块还提供建模、树评分和节点检验函数。


### 模块级代码 ([node_study.py:1](../standalone/topo/runs/node_study.py#L1))



- [node_study.py:30](../standalone/topo/runs/node_study.py#L30) `SEED = 20261128            # study key; every random stream starts from it`: 研究中各随机流共用的种子。
- [node_study.py:31](../standalone/topo/runs/node_study.py#L31) `BASE_KV, BASE_MVA = .4, .2`: 标幺制的电压和容量基准分别为 0.4 kV、0.2 MVA。
- [node_study.py:32](../standalone/topo/runs/node_study.py#L32) `BASE_KW = BASE_MVA*1000.`: 1 标幺有功功率对应 200 kW。记录订单时用这个基准换算。
- [node_study.py:34](../standalone/topo/runs/node_study.py#L34) `M = 4.6                    # margin of decisions, score units (as in Algorithm 1)`: 判定两种结构分数已经拉开所用的门槛为 m = 4.6。

### Feeder ([node_study.py:37](../standalone/topo/runs/node_study.py#L37))


构造开发和自检用馈线。一个多分支节点连接 `blocks` 条支线，每条支线有 `per` 个表计。还可指定共用线段或上游柜线。`alg2_smoke.py` 使用其中的 12 表计例子。


### Feeder.n ([node_study.py:50](../standalone/topo/runs/node_study.py#L50))



- [node_study.py:52](../standalone/topo/runs/node_study.py#L52) `return self.blocks*self.per`: 表计数等于支线数乘以每条支线的表计数。

### Feeder.name ([node_study.py:54](../standalone/topo/runs/node_study.py#L54))



- [node_study.py:57](../standalone/topo/runs/node_study.py#L57) `out = (f"d{self.blocks}_p{self.per}_r{self.r_shared:g}_e{self.excitation:g}_h{self.hours}_s{self.seed}"`: 名称中写入分支数、每支表数、共享线电阻、激励强度、小时数和种子等参数，用于标识结果行。

### LoadFeeder ([node_study.py:66](../standalone/topo/runs/node_study.py#L66))


在一条支线的母线或低压配电板上增加一个未计量负荷，用来核对其接入路径。


### LoadFeeder.name ([node_study.py:75](../standalone/topo/runs/node_study.py#L75))



- [node_study.py:77](../standalone/topo/runs/node_study.py#L77) `return super().name+(f"_L{self.hidden[0]}x{round(100*self.hidden[1])}" if self.hidden else "")`: 名称追加负荷所在支线编号和占比。

### LoadFeeder.hidden_load ([node_study.py:79](../standalone/topo/runs/node_study.py#L79))



- [node_study.py:84](../standalone/topo/runs/node_study.py#L84) `x = (1.+.8*np.sin(2*np.pi*(t/96-.55)))*np.clip(1+.04*rng.normal(size=t.size), .5, 1.5)`: 生成带晚高峰的负荷曲线，乘性扰动来自独立随机流，标准差为 4%。
- [node_study.py:85](../standalone/topo/runs/node_study.py#L85) `pl = share*float(p.sum(1).mean())*x/x.mean()`: 缩放整条曲线，使其平均功率等于全部已计量负荷平均总功率的 `share` 倍。
- [node_study.py:86](../standalone/topo/runs/node_study.py#L86) `return (1 if block < 0 else 100+block), pl, pl*math.tan(math.acos(.95))`: 返回接入母线、有功和无功，无功按功率因数 0.95 换算。

### LoadFeeder.source_lines ([node_study.py:88](../standalone/topo/runs/node_study.py#L88))



- [node_study.py:94](../standalone/topo/runs/node_study.py#L94) `return sorted((C for C in truth(self)[0] if block <= set(C)), key=len)`: 按下游表计数从少到多列出包含这条支线的真实线路，用作负荷接入路径的评分依据。

### LoadFeeder.truth_leaves ([node_study.py:96](../standalone/topo/runs/node_study.py#L96))



- [node_study.py:99](../standalone/topo/runs/node_study.py#L99) `return [(*C, self.n) if C in src else C for C in truth(self)[0]]`: 将负荷作为编号 n 的附加叶节点，加入其路径上的每条线路，得到 n + 1 个叶节点上的真实树。

### block_meters ([node_study.py:102](../standalone/topo/runs/node_study.py#L102))



- [node_study.py:103](../standalone/topo/runs/node_study.py#L103) `return [tuple(range(j*f.per, (j+1)*f.per)) for j in range(f.blocks)]`: 支线 0 的表计编号为 0 到 `per - 1`，此后各支线依次分配连续编号。

### truth ([node_study.py:106](../standalone/topo/runs/node_study.py#L106))


返回馈线各条线路的真实下游表计集合，供识别结果评分。


- [node_study.py:109](../standalone/topo/runs/node_study.py#L109) `if hasattr(f, "truth"):                # a feeder of another layout (main_cases.Case) answers itself`: 主算例有自己的网络结构，由它的 `truth()` 返回真实线路。
- [node_study.py:114](../standalone/topo/runs/node_study.py#L114) `return canonical([*flat, *([target] if target else []), *root_lines(f)]), flat, target`: 汇总支线、可选共享线和柜线，并单独返回支线和共享线供后续诊断。

### root_lines ([node_study.py:117](../standalone/topo/runs/node_study.py#L117))


列出需要在实验中评价检出和确认情况的真实柜线。


- [node_study.py:122](../standalone/topo/runs/node_study.py#L122) `return [tuple(sorted(i for j in b for i in bm[j])) for b, _, _ in f.roots]`: 对每条柜线，合并其下游各支线的表计编号并排序。

### lateral_parent ([node_study.py:125](../standalone/topo/runs/node_study.py#L125))



- [node_study.py:131](../standalone/topo/runs/node_study.py#L131) `return 200+k`: 支线接到包含它的最下游柜线末端，即母线 200 + k。无此柜线时，共享支线接母线 2，其余接母线 1。

### network ([node_study.py:134](../standalone/topo/runs/node_study.py#L134))


构造潮流计算用的母线、连接关系和支路阻抗，阻抗以欧姆表示。


- [node_study.py:145](../standalone/topo/runs/node_study.py#L145) `edge(0, 1, TRUNK[0])`: 将变压器母线 0 连到低压配电板母线 1。
- [node_study.py:151](../standalone/topo/runs/node_study.py#L151) `edge(lateral_parent(f, j), 100+j, rng.uniform(.03, .05))`: 连接上游母线与第 j 条支线，按算例种子在 0.03 至 0.05 Ω 内取电阻。
- [node_study.py:153](../standalone/topo/runs/node_study.py#L153) `edge(100+j, labels[i], rng.uniform(.015, .025))`: 增加各表计的接户线，电阻在 0.015 至 0.025 Ω 内取值。

### loads ([node_study.py:159](../standalone/topo/runs/node_study.py#L159))


生成历史期及额外时段（默认一天）的 15 分钟有功、无功和变压器电压。


- [node_study.py:161](../standalone/topo/runs/node_study.py#L161) `if getattr(f, "profiles", ()):         # a feeder with real customer profiles (main_cases.Case) answers itself`: 带有居民曲线编号的主算例调用算例自身的 loads 方法读取和生成负荷。
- [node_study.py:169](../standalone/topo/runs/node_study.py#L169) `p = mean*np.clip(1+.3*day[:, None]+f.excitation*own+.04*rng.normal(size=(4*H, f.n)), .1, 3.)`: 用共有日变化、各表计独立的逐时变化和 15 分钟噪声生成负荷。独立变化有助于区分不同线路。
- [node_study.py:171](../standalone/topo/runs/node_study.py#L171) `v0 = 1.02+.002*day+.001*rng.normal(size=H).repeat(4)`: 变压器电压包含日变化和逐小时的随机扰动。

### Meters ([node_study.py:175](../standalone/topo/runs/node_study.py#L175))


量测误差由每个表计固定的增益误差与每小时重新生成的噪声组成。


### Meters.__init__ ([node_study.py:178](../standalone/topo/runs/node_study.py#L178))



- [node_study.py:180](../standalone/topo/runs/node_study.py#L180) `self.base = physics.Meters(f.n, [SEED, f.seed, f.blocks, f.per], v_noise=f.v_noise)`: 每个算例只抽取一次固定增益。改变 `v_noise` 可调整 E6 的电压噪声水平。

### Meters.read ([node_study.py:182](../standalone/topo/runs/node_study.py#L182))



- [node_study.py:185](../standalone/topo/runs/node_study.py#L185) `rng = np.random.default_rng([SEED, 4, self.f.seed, self.f.n, hour0+k])`: 随机种子含绝对小时编号。对同一小时采取不同探测订单时，两次模拟使用相同的噪声样本。
- [node_study.py:190](../standalone/topo/runs/node_study.py#L190) `out["V"].append(v[k]*(1+b.v_gain+e(n, b.v_noise)))`: 电压读数等于真实电压乘以「1 + 固定增益误差 + 本小时噪声」。
- [node_study.py:192](../standalone/topo/runs/node_study.py#L192) `out["Ppcc"].append(s[k].real*(1+b.pcc_gain[0]+e((), b.pq_noise)))`: 用公共连接点（PCC）潮流的实部生成有功读数，并加入该处的增益误差和噪声。
- [node_study.py:195](../standalone/topo/runs/node_study.py#L195) `return dict(P=out["P"], Q=out["Q"], Y=out["V0"][:, None]**2-out["V"]**2, V0sq=out["V0"]**2,`: 将各处的带噪声电压转换为模型输入，逐表计算平方电压差 Y = V0² − V²。

### Simulator ([node_study.py:199](../standalone/topo/runs/node_study.py#L199))


给定馈线、起始小时、观测长度和可选订单，模拟表计在这些小时的读数。


### Simulator.__init__ ([node_study.py:202](../standalone/topo/runs/node_study.py#L202))



- [node_study.py:204](../standalone/topo/runs/node_study.py#L204) `self.net, self.labels = network(f)`: 建立馈线网络，并记录各表计对应的母线。
- [node_study.py:205](../standalone/topo/runs/node_study.py#L205) `self.p, self.q, self.v0 = loads(f)`: 准备历史期与额外一天的 15 分钟功率和电压输入。
- [node_study.py:207](../standalone/topo/runs/node_study.py#L207) `self.extra = f.hidden_load() if getattr(f, "hidden", ()) else None`: 若有未计量负荷，将它额外接入潮流。其功率计入 PCC，且不在用户表的功率总和中。

### Simulator.hours ([node_study.py:210](../standalone/topo/runs/node_study.py#L210))


从 `first` 起生成 `count` 小时的读数。订单按表计改变这一时段的表后功率，再由潮流计算电压响应。


- [node_study.py:217](../standalone/topo/runs/node_study.py#L217) `p += np.asarray(order, float)[None, :]`: 对每个表计，把订单的有功变化加到原负荷。
- [node_study.py:221](../standalone/topo/runs/node_study.py#L221) `order, v, s, _ = physics.power_flow(self.net, self.labels, p, q, v0, extra)`: 对各 15 分钟时段求交流潮流，得到母线电压和 PCC 复功率。
- [node_study.py:224](../standalone/topo/runs/node_study.py#L224) `return self.meters.read(first, h(p), h(q), h(v), h(v0), h(s))`: 先将潮流结果按小时平均，再生成带表计误差的读数。

### Simulator.history ([node_study.py:226](../standalone/topo/runs/node_study.py#L226))



- [node_study.py:227](../standalone/topo/runs/node_study.py#L227) `return self.hours(0, self.f.hours)`: 从第 0 小时开始生成指定历史长度的被动观测。

### join ([node_study.py:230](../standalone/topo/runs/node_study.py#L230))



- [node_study.py:231](../standalone/topo/runs/node_study.py#L231) `return {k: np.concatenate([a[k], b[k]]) for k in a}`: 按时间拼接同名观测数组。探测日据此逐小时扩充数据。

### code_version ([node_study.py:237](../standalone/topo/runs/node_study.py#L237))


记录 Git 提交和指定源码目录内已跟踪文件的修改状态，随结果行保存。


- [node_study.py:246](../standalone/topo/runs/node_study.py#L246) `commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=here, capture_output=True, text=True,`: 查找本次运行对应的 Git 提交。独立复制的目录若无仓库信息，则记为空。
- [node_study.py:253](../standalone/topo/runs/node_study.py#L253) `_CODE = dict(commit=commit, dirty=dirty)`: 同一进程缓存第一次查询得到的提交和修改状态。

### model_of ([node_study.py:257](../standalone/topo/runs/node_study.py#L257))



- [node_study.py:261](../standalone/topo/runs/node_study.py#L261) `u = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])`: 用 PCC 与用户表功率及电压构造经校正的功率平衡，估算未计量功率。
- [node_study.py:263](../standalone/topo/runs/node_study.py#L263) `load = abs(load_share(data["P"], u)) >= GATE`: 未显式指定负荷开关时，以估计占比的绝对值是否达到 1% 决定是否增加叶节点。探测日可固定日初决定，使当日候选树的叶节点一致。

### score ([node_study.py:267](../standalone/topo/runs/node_study.py#L267))



- [node_study.py:269](../standalone/topo/runs/node_study.py#L269) `return Fitter(model, lines).crit(lines)*model.N/2`: 将归一化拟合准则换算为树评分 H。算法 2 比较两棵树的 H 差，分数较低的树拟合与复杂度折衷更优。

### widest ([node_study.py:272](../standalone/topo/runs/node_study.py#L272))



- [node_study.py:274](../standalone/topo/runs/node_study.py#L274) `node, kids = max(children(fam, model.leaves).items(), key=lambda kv: len(kv[1]))`: 在所有节点中选直接子节点最多的一个。

### union_search ([node_study.py:278](../standalone/topo/runs/node_study.py#L278))


在一个节点的子节点组合中做局部搜索，为节点混合整数二次规划（MIQP）提供初始候选。在限时求解中，初始候选可能影响最终保留的解。


- [node_study.py:294](../standalone/topo/runs/node_study.py#L294) `S, value = (start, best_of([start])[1]) if start is not None else \`: 从指定组合开始。否则在可用的两两组合中取分数最低者。
- [node_study.py:297](../standalone/topo/runs/node_study.py#L297) `T, v = best_of([S ^ {a} for a in range(d)])`: 每次尝试添加或移除一个子节点，直至这种单步变动无法改善分数。

### node_scan ([node_study.py:304](../standalone/topo/runs/node_study.py#L304))


在固定节点上搜索一条新线。选中一个子节点组合后，可排除该组合再求一次，比较其它组合，并用求解器界限判断当前证据够不够。


- [node_study.py:322](../standalone/topo/runs/node_study.py#L322) `line, value, status, bound = node_miqp(model, tree, kids, seconds, seed, return_bound=True, start=start)`: 调用节点 MIQP，取回限时内找到的组合、目标值、求解状态及下界。
- [node_study.py:332](../standalone/topo/runs/node_study.py#L332) `max_gain = (base-min(bound, upper))*half`: 用有效的目标下界换算该节点任一组合可取得的最大分数改善上界。
- [node_study.py:339](../standalone/topo/runs/node_study.py#L339) `line2, _, status2, bound2 = node_miqp(model, tree, kids, seconds, seed, return_bound=True, exclude=[chosen],`: 启用替代检验时，排除已选的并集，再求次优候选和相应下界。
- [node_study.py:349](../standalone/topo/runs/node_study.py#L349) `out["decision"] = "present" if present else ("absent" if max_gain is not None and max_gain <= -M else "open")`: 增益至少为 m，且启用替代检验时相对次优并集的分差下界也达到 m，才标为存在。若最大可能增益不高于 −m，则标为缺失，余下情形保持待定。

### node_label ([node_study.py:353](../standalone/topo/runs/node_study.py#L353))


删除待检线路，把其子节点接回父节点。检查直接删除或改用同一父节点的另一种子节点组合会损失多少分数。若两个组合仅涉及未计量负荷归属的差别，则交由负荷位置检验。


- [node_study.py:366](../standalone/topo/runs/node_study.py#L366) `parent = min((C for C in fam if set(line) < set(C)), key=len)`: 在严格包含该线路的集合中取最小者，即其父节点。
- [node_study.py:370](../standalone/topo/runs/node_study.py#L370) `gap_flat = (Fitter(model, rest).crit(rest)-h_tree)*half`: 删除该线路后重拟合，计算 H 相对原树的增量。
- [node_study.py:373](../standalone/topo/runs/node_study.py#L373) `same = [chosen ^ {load}] if load is not None and 2 <= len(chosen ^ {load}) < len(kids) else []   # the load alone`: 当负荷是单独的子节点时，一条线只改变负荷归属而保持电表不变的可行并集也被排除。它归入负荷位置检验。
- [node_study.py:378](../standalone/topo/runs/node_study.py#L378) `other, _, status, bound = node_miqp(model, rest, kids, seconds, seed, return_bound=True,`: 排除原组合后，求另一个可行组合，并记录覆盖其余允许组合的求解器下界。
- [node_study.py:384](../standalone/topo/runs/node_study.py#L384) `gap_other_low = ((min(bound, refit) if bound is not None and bound <= refit+1e-7 else -math.inf)`: 将有效下界换算成替代组合相对原树的最小分差下界。缺少可用界时取负无穷，保留待定。
- [node_study.py:392](../standalone/topo/runs/node_study.py#L392) `out["decision"] = "decided" if out["gap_low"] >= M else "open"`: 删除和替换两种情形的分差下界均达到 m，才确认该线通过节点检验。

### grouping_f1 ([node_study.py:396](../standalone/topo/runs/node_study.py#L396))



- [node_study.py:400](../standalone/topo/runs/node_study.py#L400) `return 2*len(found & true)/(len(found)+len(true))`: F1 = 2 × 共有线路数 /（识别线路数 + 真实线路数）。两边都没有线路时取 1。

## standalone/topo/runs/main_cases.py


主算例含八种布局，每个种子默认抽样两次。布局固定网络和电缆，种子与抽样编号决定居民负荷曲线和起始日期。A 系列及 N0 使用普通住户。对应的 M 系列沿用相同网络与抽样，以 0.6 的概率为各表计配置光伏和电池。识别结果与 `Case.truth()` 比较。模块开头保留的研究脚本命令需在完整版 `ptid` 中运行。


### 模块级代码 ([main_cases.py:1](../standalone/topo/runs/main_cases.py#L1))



- [main_cases.py:70](../standalone/topo/runs/main_cases.py#L70) `LOAD_SCALE = 3.                      # real (EDP) home profiles times 3: houses, mean about 0.7 kW`: 将 EDP 居民曲线放大三倍，以得到算例中的家庭用电水平。
- [main_cases.py:72](../standalone/topo/runs/main_cases.py#L72) `FUSE_KW = 14.5                        # a house's main fuse (63 A at 230 V): no hourly load above it`: 以 14.5 kW 的家庭进线限值截断原始逐小时负荷。
- [main_cases.py:92](../standalone/topo/runs/main_cases.py#L92) `"mg_balanced": dict(share=.6, kwp=(2., 4.), bat_kw=(3., 6.), hours=4., tou=0., room=1., import_kw=FUSE_KW,`: M 系列按住户独立抽样配置微网。光伏为 2 至 4 kWp，电池为 3 至 6 kW、额定时长 4 小时，按自发自用运行。探测容量按电池额定功率设置。
- [main_cases.py:99](../standalone/topo/runs/main_cases.py#L99) `PV_DIR = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))/"pvgis_oviedo_2019"   # standalone/data (setup_data.py)`: 从 STANDALONE_DATA 指定的数据目录读取光伏曲线，默认使用独立包 data 目录下的 pvgis_oviedo_2019。
- [main_cases.py:106](../standalone/topo/runs/main_cases.py#L106) `DATA_HOURS = 192+24`: 每次先覆盖 8 天加 1 个预留日，再截取所需长度，使不同时长的运行共用相同的前段数据。
- [main_cases.py:130](../standalone/topo/runs/main_cases.py#L130) `MIXES = {"base": (.15, .55, .30),     # shares of child kinds: home, lateral, split`: 基本布局三类分支的抽取概率依次为 15%、55%、30%，对应单户、含 3 至 4 户的普通支线，以及含 3 户次支线和另 1 至 2 户的分叉支线。

### later_days ([main_cases.py:109](../standalone/topo/runs/main_cases.py#L109))



- [main_cases.py:111](../standalone/topo/runs/main_cases.py#L111) `return [np.random.default_rng([*key, 1, d]) for d in range(max(0, -(-(hours-DATA_HOURS)//24)))]`: 超出基础时段的每一天使用自己的随机流。延长算例不会重抽之前的时段。

### pv_profiles ([main_cases.py:114](../standalone/topo/runs/main_cases.py#L114))



- [main_cases.py:126](../standalone/topo/runs/main_cases.py#L126) `local = k+1+(dst[0] <= k < dst[1])`: 将 PVGIS 的世界协调时换算为西班牙当地时间，计入 2019 年夏令时。

### Case ([main_cases.py:135](../standalone/topo/runs/main_cases.py#L135))


保存单次评估所用的馈线分支、柜线、用户样本、观测时段、光伏和电池，以及可选的未计量负荷。


### Case.n ([main_cases.py:160](../standalone/topo/runs/main_cases.py#L160))



- [main_cases.py:162](../standalone/topo/runs/main_cases.py#L162) `return sum(sum(k) for k in self.kids)`: 将各分支的住户数量相加，得到表计总数。

### Case.blocks ([main_cases.py:164](../standalone/topo/runs/main_cases.py#L164))



- [main_cases.py:166](../standalone/topo/runs/main_cases.py#L166) `return len(self.kids)`: 返回配电板下游分支数，供生成表计误差的随机种子使用。

### Case.per ([main_cases.py:168](../standalone/topo/runs/main_cases.py#L168))



- [main_cases.py:170](../standalone/topo/runs/main_cases.py#L170) `return 0`: 主算例各分支户数不同，接口字段 `per` 固定返回 0。

### Case.name ([main_cases.py:172](../standalone/topo/runs/main_cases.py#L172))



- [main_cases.py:175](../standalone/topo/runs/main_cases.py#L175) `return f"main_{self.label}{tag}_n{self.n}_s{self.seed}"`: 名称包含布局、抽样、表数和种子，例如 `main_edp_dev_A1_0_n52_s81`。存在未计量负荷时，名称还含位置、占比和类型。

### Case.key ([main_cases.py:177](../standalone/topo/runs/main_cases.py#L177))



- [main_cases.py:180](../standalone/topo/runs/main_cases.py#L180) `return zlib.crc32(f"{self.twin or self.label}|{self.seed}".encode())`: M 算例使用配对 A 算例的随机键，保证用户抽样、日期和对应噪声可比较。

### Case.mg ([main_cases.py:182](../standalone/topo/runs/main_cases.py#L182))



- [main_cases.py:187](../standalone/topo/runs/main_cases.py#L187) `is_mg = rng.random(n) < d["share"]`: 逐表计抽取微网标记，并生成相应的装机容量、屋顶朝向和电池参数。

### Case.mg_room ([main_cases.py:194](../standalone/topo/runs/main_cases.py#L194))



- [main_cases.py:196](../standalone/topo/runs/main_cases.py#L196) `return self.mg()[3]*DERS[self.der]["room"] if self.der else np.zeros(self.n)`: 返回每个表计可供订单调用的电池功率（kW）。M 系列中普通住户在此处为零。A 系列的可调容量在探测模块内设置。

### Case.mg_net ([main_cases.py:198](../standalone/topo/runs/main_cases.py#L198))


模拟微网公共连接点的净有功，在居民用电中扣除光伏发电，再计入电池充放电。


- [main_cases.py:212](../standalone/topo/runs/main_cases.py#L212) `day0 = int(rng.integers(PV_DAYS[0], PV_DAYS[1]-DATA_HOURS//24))`: 按算例抽取光伏序列的起始日。
- [main_cases.py:214](../standalone/topo/runs/main_cases.py#L214) `net = p-sun*kwp[None, :]*np.clip(1+.05*rng.normal(size=p.shape), 0., None)`: 光伏发电量随屋顶朝向、装机容量及标准差为 5% 的随机扰动变化。
- [main_cases.py:218](../standalone/topo/runs/main_cases.py#L218) `want = np.where(net[t] < 0, np.minimum(-net[t], bat), -np.minimum(np.clip(net[t], 0., None), bat))`: 优先用光伏余电给电池充电，仍需购电时优先放电，充放功率受电池功率限制。
- [main_cases.py:224](../standalone/topo/runs/main_cases.py#L224) `b = np.minimum(b, np.maximum(DERS[self.der]["import_kw"]-net[t], 0.))`: 限制充电导致的额外购电量，使其处于入户功率限值所余的空间内。

### Case.loads ([main_cases.py:231](../standalone/topo/runs/main_cases.py#L231))



- [main_cases.py:238](../standalone/topo/runs/main_cases.py#L238) `return self.mg_net(p*BASE_KW)/BASE_KW, p*TAN_PF, v0`: M 系列返回含光伏、电池的净有功。无功由原负荷按功率因数 0.95 得到。

### Case.demand ([main_cases.py:241](../standalone/topo/runs/main_cases.py#L241))



- [main_cases.py:248](../standalone/topo/runs/main_cases.py#L248) `x = np.minimum(pool_profiles(self.pool)[np.array(self.profiles)][:, self.start:self.start+H].T*self.scale,`: 用用户编号和起始小时裁取 EDP 居民曲线，按算例缩放并限制在家庭进线容量以内。
- [main_cases.py:253](../standalone/topo/runs/main_cases.py#L253) `e, z = rng.normal(size=(4*DATA_HOURS, self.n)), rng.normal(size=DATA_HOURS)`: 先为固定基础时段生成用户功率与 PCC 电压扰动，使长短算例的共同小时得到同一批样本。
- [main_cases.py:256](../standalone/topo/runs/main_cases.py#L256) `p = np.repeat(x, 4, axis=0)*np.clip(1+.04*e[:4*H], .5, 1.5)/BASE_KW`: 将每个小时的值复制到四个 15 分钟时段，叠加 4% 的乘性扰动，再换算为标幺值。

### Case.source_host ([main_cases.py:261](../standalone/topo/runs/main_cases.py#L261))



- [main_cases.py:272](../standalone/topo/runs/main_cases.py#L272) `return 300+split[0] if split else 100+[j for j in inside if self.kids[j] != (1,)][0]`: `end` 优先接到第一条柜线后首个分叉支线的次支线母线，无此分叉时选普通支线。`board` 和 `cabinet` 分别取母线 1、200。

### Case.hidden_load ([main_cases.py:274](../standalone/topo/runs/main_cases.py#L274))


将一个未计量设备接到母线 900，通过 0.02 Ω 的独立电缆与宿主相连。设备可为居民负荷、路灯、充电器或光伏，其平均有功幅值按 `share` 缩放。


- [main_cases.py:295](../standalone/topo/runs/main_cases.py#L295) `who = rng.choice(free, max(1, round(share*self.n)), replace=False)`: 居民类型从同一配置池中抽取本算例尚未分给表计的用户，且不重复取样。
- [main_cases.py:298](../standalone/topo/runs/main_cases.py#L298) `p = (p*(target/p[:4*DATA_HOURS].mean()))[:4*H]    # their real shape, at the share's mean`: 用基础时段均值缩放实际用户曲线，保持其形状并达到指定占比。
- [main_cases.py:309](../standalone/topo/runs/main_cases.py#L309) `return 900, (-target*x/x[:4*DATA_HOURS].mean())[:4*H], np.zeros(4*H)`: 光伏类型用负有功表示发电，无功设为零。

### Case.source_lines ([main_cases.py:320](../standalone/topo/runs/main_cases.py#L320))



- [main_cases.py:330](../standalone/topo/runs/main_cases.py#L330) `true, out, b = set(self.truth()[0]), [], self.source_host()`: 从负荷的接入母线出发，沿馈线向上游遍历。
- [main_cases.py:333](../standalone/topo/runs/main_cases.py#L333) `if g in true and g not in out:`: 将经过且尚未记录的真实下游集合加入结果，组成该负荷的真实路径。

### Case.truth_leaves ([main_cases.py:338](../standalone/topo/runs/main_cases.py#L338))



- [main_cases.py:341](../standalone/topo/runs/main_cases.py#L341) `return [(*C, self.n) if C in src else C for C in self.truth()[0]]`: 对真实路径上的每个下游集合加入叶节点 n，得到包含未计量负荷的真值树。

### Case.kid_meters ([main_cases.py:343](../standalone/topo/runs/main_cases.py#L343))



- [main_cases.py:346](../standalone/topo/runs/main_cases.py#L346) `out.append(tuple(range(i, i+sum(k))))`: 按分支顺序给每个分支的表计分配连续编号。

### Case.singles ([main_cases.py:350](../standalone/topo/runs/main_cases.py#L350))



- [main_cases.py:352](../standalone/topo/runs/main_cases.py#L352) `return [m[0] for k, m in zip(self.kids, self.kid_meters()) if k == (1,)]`: 取直接接入的单户表计编号。

### Case.root_lines ([main_cases.py:354](../standalone/topo/runs/main_cases.py#L354))



- [main_cases.py:356](../standalone/topo/runs/main_cases.py#L356) `return [tuple(sorted(i for j in kids for i in km[j])) for kids, _, _ in self.roots]`: 合并每条柜线后的各分支表计，形成“柜线检出数”和“确认数”的真值分母。

### Case.truth ([main_cases.py:358](../standalone/topo/runs/main_cases.py#L358))


建立用于评分的真实线路集合，包含有至少两个下游表计的支线、次支线和柜线。


- [main_cases.py:362](../standalone/topo/runs/main_cases.py#L362) `laterals = [m for m in km if len(m) >= 2]`: 普通支线需有至少两个表计才构成可评估线路，单户由叶节点表示。
- [main_cases.py:363](../standalone/topo/runs/main_cases.py#L363) `subs = [m[:k[0]] for k, m in zip(self.kids, km) if len(k) == 2 and k[0] >= 2]`: 抽取分叉支线末端的次支线集合，例如末端共线的三个住户。
- [main_cases.py:367](../standalone/topo/runs/main_cases.py#L367) `return canonical([*flat, *self.root_lines()]), flat, None`: 将支线与次支线并入柜线集合，去重并规范排序。

### Case.cabinets ([main_cases.py:369](../standalone/topo/runs/main_cases.py#L369))



- [main_cases.py:371](../standalone/topo/runs/main_cases.py#L371) `return max(self.cabinet)+1 if self.cabinet else 1`: 返回不同供电柜的数量。未配置分柜目录时按一个低压配电板处理。

### Case.cabinet_bus ([main_cases.py:373](../standalone/topo/runs/main_cases.py#L373))



- [main_cases.py:375](../standalone/topo/runs/main_cases.py#L375) `return 1 if self.cabinets == 1 else 10+self.cabinet[j]`: 单个配电板时返回母线 1。多个供电柜时按分支所属柜返回对应母线。

### Case.parent ([main_cases.py:377](../standalone/topo/runs/main_cases.py#L377))



- [main_cases.py:380](../standalone/topo/runs/main_cases.py#L380) `return 200+min(inside, key=lambda k: len(self.roots[k][0])) if inside else self.cabinet_bus(j)`: 将分支连到包含它的最下游柜线。若无柜线覆盖，则接到其配电板母线。

### Case.network ([main_cases.py:382](../standalone/topo/runs/main_cases.py#L382))



- [main_cases.py:385](../standalone/topo/runs/main_cases.py#L385) `rng = np.random.default_rng([SEED, 12, self.topo] if self.topo else [SEED, 12, self.key] if self.profiles`: 用布局的拓扑标识设定电缆随机种子。同一布局的不同客户抽样复用相同线路参数。
- [main_cases.py:398](../standalone/topo/runs/main_cases.py#L398) `edge(self.cabinet_bus(kids[0]) if parent < 0 else 200+parent, 200+k, r)`: 按布局的电阻 r 连接上级母线和柜线末端。主布局的短柜线电阻为 0.0025 Ω，电压降小，识别所能利用的差异也小。
- [main_cases.py:405](../standalone/topo/runs/main_cases.py#L405) `edge(self.parent(j), 100+j, lat)`: 连接普通支线电缆，电阻取 0.03 至 0.05 Ω。
- [main_cases.py:408](../standalone/topo/runs/main_cases.py#L408) `edge(100+j, 300+j, sub)`: 连接次支线电缆，电阻取 0.035 至 0.05 Ω。
- [main_cases.py:412](../standalone/topo/runs/main_cases.py#L412) `edge(self.source_host(), 900, .02)`: 最后添加未计量负荷的专用电缆，使有、无该负荷的配对算例保留相同的其余电缆。

### pool_profiles ([main_cases.py:418](../standalone/topo/runs/main_cases.py#L418))



- [main_cases.py:421](../standalone/topo/runs/main_cases.py#L421) `return load_pool(name)[0]`: 按开发池或测试池名称读取 EDP 负荷曲线，并缓存结果。

### draw_kids ([main_cases.py:424](../standalone/topo/runs/main_cases.py#L424))



- [main_cases.py:435](../standalone/topo/runs/main_cases.py#L435) `kids.append((3, int(rng.integers(1, 3))))`: 分叉支线的次支线有 3 户，在上一级支线母线还接 1 至 2 户。

### make_main ([main_cases.py:482](../standalone/topo/runs/main_cases.py#L482))


为给定布局构造一次评估用馈线。保留布局的固定网络，按种子和抽样编号分配用户及起始日期。


- [main_cases.py:485](../standalone/topo/runs/main_cases.py#L485) `topo = zlib.crc32(f"main|{spec.get('topo', layout)}".encode())`: 从布局名生成网络的随机键，配对布局共用此键，例如 M1 使用 A1 的键。
- [main_cases.py:496](../standalone/topo/runs/main_cases.py#L496) `roots.append((tuple(sorted(free[:size])), float(spec["r"]), parent))`: 按布局指定柜线下游分支。A1 从 16 条中选 12 条。A2s2 外层含 15 条、内层 10 条。A2p 两条并列柜线分别含 8 条和 7 条。N0 无柜线。
- [main_cases.py:502](../standalone/topo/runs/main_cases.py#L502) `profiles = tuple(int(i) for i in lr.choice(pool_profiles(pool).shape[0], n, replace=False))`: 每个表计对应一条 EDP 用户曲线，单个算例内不重复抽样。
- [main_cases.py:504](../standalone/topo/runs/main_cases.py#L504) `return Case(kids=kids, roots=tuple(roots), label=label, seed=seed, profiles=profiles, pool=pool,`: 除结构和用户分配外，`Case` 也保存本次抽取的曲线起始位置。

### prune ([main_cases.py:508](../standalone/topo/runs/main_cases.py#L508))


算法 1 第 15 步重新检查已加入的线。每轮比较删一条线增加的 H 与其父节点的额外复杂度代价。若有线路带来的改善低于该代价，先删除差额最小者再重算。较晚加入的线可能已经解释了早期候选所拟合的数据。


- [main_cases.py:525](../standalone/topo/runs/main_cases.py#L525) `price = gamma*math.log(2**c-c-2) if c > K else 0.`: 设 c 为删除该线后父节点的子节点数。c 超过 K 时，额外代价为 γ ln(2ᶜ − c − 2)，其余节点取零。
- [main_cases.py:526](../standalone/topo/runs/main_cases.py#L526) `margin = score(model, rest)-h-price`: 删除该线的分数增量再减去额外代价，就是保留该线的净收益。
- [main_cases.py:527](../standalone/topo/runs/main_cases.py#L527) `if margin < 0 and (worst is None or margin < worst[0]):`: 找到净收益最小的负值，删除对应线路，并针对新树重新计算。

### right_paths ([main_cases.py:535](../standalone/topo/runs/main_cases.py#L535))



- [main_cases.py:540](../standalone/topo/runs/main_cases.py#L540) `ok = [{C for C in tree if i in C} == {C for C in true if i in C} for i in meters]`: 比较从每个表计到变压器所经过的全部下游集合。两边的集合族完全相同时，该表计的路径计为正确。

### mast_metrics ([main_cases.py:544](../standalone/topo/runs/main_cases.py#L544))



- [main_cases.py:549](../standalone/topo/runs/main_cases.py#L549) `return mast.metrics(tree, f.truth()[0], f.n)`: 对识别树和真值树计算最大一致子树（MAST），用来评价能同时保留多少表计。

## standalone/topo/runs/node_probe2.py


探测实验在日初先用 x 天被动数据调用 `refit`，此后每个探测日结束时再用全部已收数据拟合。这里实现了最后的结构调整、逐表移动、柜线检验、未计量负荷定位和真值评分。当前独立入口由 `alg2.configure` 设定为 X240 参数。文件顶部说明描述的是早期 N10 试验。


### 模块级代码 ([node_probe2.py:1](../standalone/topo/runs/node_probe2.py#L1))



- [node_probe2.py:60](../standalone/topo/runs/node_probe2.py#L60) `CAPS = {ARM: (150., 2000.)}`: 模块加载时的预算仅为初值，`alg2.configure` 改为每小时 2,000 元、每天 30,000 元。
- [node_probe2.py:61](../standalone/topo/runs/node_probe2.py#L61) `SPLITS, SECONDS = (1, 2, 3), 60.`: `SECONDS` 为默认 60 秒，供翻转检验等调用使用。当前 `refit` 的根节点换线另取 X240 的节点时限 240 秒。
- [node_probe2.py:62](../standalone/topo/runs/node_probe2.py#L62) `ST = settings(SHORT)["D"]`: 模块先生成旧试验 D 的参数，运行独立探测算法时再由 `alg2.configure` 替换为 X240。
- [node_probe2.py:224](../standalone/topo/runs/node_probe2.py#L224) `KEEP_MARGIN = 0.       # with KEEP_BETTER: the new tree must beat the day's starting tree by this much (m: a change made`: 模块初始值为零。独立版配置时将 KEEP_MARGIN 设为 m，日终重新识别的树须比处理后的原领先树低超过 m 才替换。
- [node_probe2.py:227](../standalone/topo/runs/node_probe2.py#L227) `PREV_POLISH = 1e-3     # the end of a probing day polishes its leader with moves gaining more than this. main_cases sets m`: PREV_POLISH 初始值为 0.001，探测配置改为 m。精修原领先树时，移动一只表所带来的降分须超过该门槛。

### move ([node_probe2.py:66](../standalone/topo/runs/node_probe2.py#L66))


移动一个叶节点 i。先把它从每条线路的下游集合移除，再将其加入覆盖目标位置的各集合。表计重挂、单表检验及未计量负荷换位都复用此操作。


- [node_probe2.py:75](../standalone/topo/runs/node_probe2.py#L75) `target = None if dest is None else set(dest)-{i}`: 去掉 i 自身，得到目标处其余叶节点的集合。目标为空表示移到根部。
- [node_probe2.py:79](../standalone/topo/runs/node_probe2.py#L79) `if target is not None and target <= s:`: 若某条线覆盖目标集合，就把 i 重新加入它的下游集合。
- [node_probe2.py:81](../standalone/topo/runs/node_probe2.py#L81) `if 2 <= len(s) < leaves:`: 去掉只剩一个或零个叶节点的集合，以及覆盖所有叶节点的集合。

### meter_options ([node_probe2.py:86](../standalone/topo/runs/node_probe2.py#L86))



- [node_probe2.py:93](../standalone/topo/runs/node_probe2.py#L93) `moved = move(tree, i, dest, leaves)`: 对单个叶节点尝试挂到根部或树中任一线路下面。
- [node_probe2.py:91](../standalone/topo/runs/node_probe2.py#L91) `if cross is not None and (i in cross) == (dest is not None and set(dest)-{i} <= set(cross)):`: 指定 `cross` 时，只考察将 i 移入或移出该线下游范围的动作，用于单表跨界检验。
- [node_probe2.py:94](../standalone/topo/runs/node_probe2.py#L94) `if moved != tree and laminar(moved) and all(moved != T for _, T in out):    # (move keeps a tree laminar)`: 只保留确有改变、没有交叉线路且尚未列出的移动结果。

### meter_moves ([node_probe2.py:99](../standalone/topo/runs/node_probe2.py#L99))



- [node_probe2.py:111](../standalone/topo/runs/node_probe2.py#L111) `best[i] = min(((fit.crit(T)*half-h0, dest, T) for dest, T in cands), key=lambda x: x[0])`: 对每个叶节点在其候选移动中选 H 最小者，记录 H(移后) − H(原树)、目的地及新树。同一个表计的候选共用拟合器。

### load_place ([node_probe2.py:124](../standalone/topo/runs/node_probe2.py#L124))


输出未计量负荷到根的路径，并尝试移动这个负荷。其它位置中最小的 H 增量称为位置分差。分差至少为 m + ln 50 ≈ 8.512 才判定位置。有真值时，由 `outcome` 另外记录路径是否正确。


- [node_probe2.py:132](../standalone/topo/runs/node_probe2.py#L132) `path = [list(i for i in C if i != s) for C in sorted(tree, key=len) if s in C]`: 按下游集合由小到大列出包含该负荷的线路，并去除负荷自身的编号，得到其经过的表计分组。
- [node_probe2.py:133](../standalone/topo/runs/node_probe2.py#L133) `move_ = meter_moves(model, tree, model.n, which=[s]).get(s)`: 固定其它叶节点，仅让未计量负荷移动，找出得分最佳的其它位置。
- [node_probe2.py:135](../standalone/topo/runs/node_probe2.py#L135) `return dict(path=path, place=path[0] if path else "root", gap=gap, decided=gap >= PLACE_MARGIN,`: 以最小分差与 `PLACE_MARGIN` 比较。比常规门槛 m 多加 ln 50，是对搜索约 50 个位置设置的额外门槛。

### polish ([node_probe2.py:139](../standalone/topo/runs/node_probe2.py#L139))



- [node_probe2.py:144](../standalone/topo/runs/node_probe2.py#L144) `best = min(meter_moves(model, tree, n).items(), key=lambda kv: kv[1][0], default=None)`: 对全部叶节点的候选移动排序，选择能使 H 下降最多的动作。
- [node_probe2.py:145](../standalone/topo/runs/node_probe2.py#L145) `if best is None or best[1][0] >= -margin:`: 若最好的移动也无法使 H 下降超过 `margin` 则停止。算法 1 默认取 0.001。日末调整原领先树时取 m。总移动次数还受叶节点数限制。

### certify ([node_probe2.py:152](../standalone/topo/runs/node_probe2.py#L152))


算法 1 第 17 步对一条线做两项局部检验。一项比较删除该线或在同一节点改接下游组合后的分数，另一项比较单个表计跨过该线边界后的分数。两项都达到门槛才确认该线。


- [node_probe2.py:157](../standalone/topo/runs/node_probe2.py#L157) `lab = node_label(model, tree, line, seconds)`: 对这条线做节点翻转检验。在搜索其它组合时排除原组合，默认时限为 60 秒。
- [node_probe2.py:158](../standalone/topo/runs/node_probe2.py#L158) `gap = min((g for g, _, _ in meter_moves(model, tree, n, cross=tuple(line), which=range(model.n)).values()),`: 枚举真实表计的可行单表跨界移动，取 H 的最小增量。未计量负荷的位置另行检查。
- [node_probe2.py:161](../standalone/topo/runs/node_probe2.py#L161) `decided=lab["decision"] == "decided" and gap >= M)`: 节点分差下界与单表移动的最小分差均达到 m 时，`decided` 才为真。

### meter_lines ([node_probe2.py:164](../standalone/topo/runs/node_probe2.py#L164))



- [node_probe2.py:169](../standalone/topo/runs/node_probe2.py#L169) `g = tuple(i for i in C if i < n)`: 将每条线投影到表计编号 0 至 n − 1，随后可与同样以表计表示的真值比较。

### outcome ([node_probe2.py:175](../standalone/topo/runs/node_probe2.py#L175))


将识别树与仿真真值对照。记录真实柜线的检出与确认、覆盖超过半数表计的错误线路及其确认状态、漏掉的支线、F1，以及可选的负荷位置。


- [node_probe2.py:179](../standalone/topo/runs/node_probe2.py#L179) `found = [rl in set(meter) for rl in roots]`: 对每条真实柜线，检查其下游表计集合是否出现在识别树中。
- [node_probe2.py:180](../standalone/topo/runs/node_probe2.py#L180) `cert = [certify(model, tree, line_of[rl], n, seconds) if ok else None for rl, ok in zip(roots, found)]`: 对已找到的真实柜线逐条调用相同的局部确认检验。
- [node_probe2.py:181](../standalone/topo/runs/node_probe2.py#L181) `extra = [dict(line=list(C), **certify(model, tree, line_of[C], n, seconds)) for C in set(meter)-set(true)`: 对多报的线路中覆盖严格超过半数表计的部分，逐条执行确认检验。
- [node_probe2.py:187](../standalone/topo/runs/node_probe2.py#L187) `wrong=sum(x["decided"] for x in extra), wrong_node=sum(x["node"] == "decided" for x in extra),`: `wrong` 统计上述大范围错误线路中通过两项检验者。`wrong_node` 只要求通过节点检验。
- [node_probe2.py:195](../standalone/topo/runs/node_probe2.py#L195) `out["load"]["path_right"] = sorted(map(tuple, place["path"])) == sorted(f.source_lines())`: 当仿真含未计量负荷时，比较识别路径与实际接入位置的上游线路集合。

### hour_fit ([node_probe2.py:199](../standalone/topo/runs/node_probe2.py#L199))



- [node_probe2.py:205](../standalone/topo/runs/node_probe2.py#L205) `return round((rss-model.n)/math.sqrt(2*model.n), 2)`: 将最后一小时的归一化残差平方和减去表计数 n，再除以 √(2n)。这是记录拟合情况的诊断量，在相应误差近似下可按标准正态尺度解释。

### finish ([node_probe2.py:208](../standalone/topo/runs/node_probe2.py#L208))


算法 1 第 14 步先尝试在根部换线，再尝试逐个移动叶节点。如果最大下游集合包含一条更小的线，先将最大集合移除，再比较根节点处的候选组合。


- [node_probe2.py:216](../standalone/topo/runs/node_probe2.py#L216) `raise ValueError("finish of a crossing tree")`: 输入下游集合出现交叉时抛出异常，避免以不合法的树继续调整。
- [node_probe2.py:217](../standalone/topo/runs/node_probe2.py#L217) `flat, L = question(tree)`: 返回移除最大内部线路后的树及被移除的线。若无符合条件的线路，保留原树。
- [node_probe2.py:219](../standalone/topo/runs/node_probe2.py#L219) `scan = node_scan(model, flat, seconds, node=node, flip=False)`: 用节点 MIQP 在根部找一条候选线，无需另求第二个组合。此处接收调用方传入的时限，当前算法 1 以及探测日的 `refit` 均传 240 秒。
- [node_probe2.py:221](../standalone/topo/runs/node_probe2.py#L221) `if score(model, swapped) >= score(model, tree):`: 仅在换线后的 H 严格下降时采用新树。
- [node_probe2.py:223](../standalone/topo/runs/node_probe2.py#L223) `return polish(model, swapped, model.n, margin)`: 在选定树上做逐叶移动，返回调整后的树与移动记录。

### decided ([node_probe2.py:235](../standalone/topo/runs/node_probe2.py#L235))


算法 1 第 16 步每轮寻找删掉后 H 上升最少的线。该增量低于 m 就删掉并重算，直到保留下来的每条线都通过单独删除检验。研究中的 XD 组省略此步。


- [node_probe2.py:245](../standalone/topo/runs/node_probe2.py#L245) `rise = {C: score(model, canonical(D for D in tree if D != C))-h for C in tree}`: 逐一删除各线路并重拟合，计算相对当前树的 H 增量。
- [node_probe2.py:247](../standalone/topo/runs/node_probe2.py#L247) `if rise[C] >= margin:`: 最小增量也达到门槛时结束。

### on_leaves ([node_probe2.py:254](../standalone/topo/runs/node_probe2.py#L254))



- [node_probe2.py:257](../standalone/topo/runs/node_probe2.py#L257) `return canonical(C for C in (tuple(i for i in C if i < model.leaves) for C in tree) if 2 <= len(C) < model.leaves)`: 按新模型的叶节点数投影树，剔除不再建模的负荷叶及失去内部线路资格的集合。

### refit ([node_probe2.py:260](../standalone/topo/runs/node_probe2.py#L260))


使用全部已有数据重新执行 X240 识别、根部换线、逐叶移动、剪枝和删除门槛检验。日末还会用同一数据处理原领先树并比较二者。重跑结果须使 H 降低超过 m 才取代原领先树。


- [node_probe2.py:270](../standalone/topo/runs/node_probe2.py#L270) `out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], ST)`: 传入目前全部表计和 PCC 观测，以 `alg2.configure` 设置的参数重新识别。
- [node_probe2.py:272](../standalone/topo/runs/node_probe2.py#L272) `start = out["lines"] if out["gate"]["load"] else out["tree"]`: 若决定建模未计量负荷，采用含 n + 1 个叶节点的线路集合，保留负荷位置。
- [node_probe2.py:273](../standalone/topo/runs/node_probe2.py#L273) `tree, moves = finish(model, [tuple(g) for g in start], ST.node_seconds)`: 以 X240 的 240 秒节点时限执行根部换线，再做逐叶调整，与独立算法 1 一致。
- [node_probe2.py:278](../standalone/topo/runs/node_probe2.py#L278) `raise ValueError("refit made a crossing tree")      # a tree laminar: this would be a bug`: 若完成重拟合后仍存在相交的下游集合，则报告异常。
- [node_probe2.py:280](../standalone/topo/runs/node_probe2.py#L280) `old, old_moves = finish(model, on_leaves(prev, model), ST.node_seconds, PREV_POLISH)`: 先把原领先树投影到新模型的叶节点，再为它执行同样的根部换线，逐叶调整的改善须超过 m。
- [node_probe2.py:283](../standalone/topo/runs/node_probe2.py#L283) `if score(model, old) <= score(model, tree)+KEEP_MARGIN:`: 若重跑的新树相对处理后的原领先树改善不超过 `KEEP_MARGIN`，保留后者，包括两者恰好相差 m 时。

## standalone/topo/runs/node_ladder.py


这三个函数依次确定根部应先移去哪条线、根节点有哪些子节点，以及新组合是否值得加入。函数来自研究中的 N9 实验。


### 模块级代码 ([node_ladder.py:1](../standalone/topo/runs/node_ladder.py#L1))



- [node_ladder.py:47](../standalone/topo/runs/node_ladder.py#L47) `GAMMA, SECONDS = .5, 60.`: 多分支节点的额外复杂度代价系数 γ = 0.5。

### question ([node_ladder.py:50](../standalone/topo/runs/node_ladder.py#L50))



- [node_ladder.py:54](../standalone/topo/runs/node_ladder.py#L54) `L = max(tree, key=lambda C: (len(C), C)) if tree else None`: 选下游叶节点最多的线。同样大时按编号元组打破平局。
- [node_ladder.py:55](../standalone/topo/runs/node_ladder.py#L55) `if L is None or not any(set(C) < set(L) for C in tree):`: 树为空，或最大线路下游不再包含其它整条线路时，跳过移除步骤。
- [node_ladder.py:57](../standalone/topo/runs/node_ladder.py#L57) `return canonical(C for C in tree if C != L), L`: 返回其余线路构成的树，以及移走的那条线路。

### root_of ([node_ladder.py:60](../standalone/topo/runs/node_ladder.py#L60))



- [node_ladder.py:63](../standalone/topo/runs/node_ladder.py#L63) `node = max(kids, key=len)`: 找到覆盖全部叶节点的根集合并取其直接子节点。

### final_tree ([node_ladder.py:67](../standalone/topo/runs/node_ladder.py#L67))



- [node_ladder.py:74](../standalone/topo/runs/node_ladder.py#L74) `need = 0. if replaces or c <= K else GAMMA*log(2**c-c-2)`: 替换刚移除的线路或子节点数 c ≤ K 时，额外代价为零。宽节点新增线路时，须计入 γ ln(2ᶜ − c − 2)。
- [node_ladder.py:75](../standalone/topo/runs/node_ladder.py#L75) `return canonical([*flat, tuple(scan["line"])]) if scan["gain"] > need else flat`: 只有候选组合的改善严格超过额外代价时，才将它加入剩余的树。

## standalone/topo/runs/node_pipeline.py



### 模块级代码 ([node_pipeline.py:1](../standalone/topo/runs/node_pipeline.py#L1))



- [node_pipeline.py:24](../standalone/topo/runs/node_pipeline.py#L24) `SHORT = Settings(rounds=2, repairs=10, short_seconds=20, long_seconds=20, flip_seconds=10, node_seconds=30,`: SHORT 是早期试验的短时限配置，用于构造默认的初始 ST。独立版的探测入口会通过 configure 覆盖它。

## standalone/topo/runs/node_roots_e2e.py



### settings ([node_roots_e2e.py:42](../standalone/topo/runs/node_roots_e2e.py#L42))



- [node_roots_e2e.py:43](../standalone/topo/runs/node_roots_e2e.py#L43) `return {"B": replace(st, wide_node_miqp=False, node_swap=True), "D": replace(st, node_gamma=.5, node_swap=True)}`: 这里设置早期的 B、D 两组参数。日内重识别的初始 ST 取 D，进入独立版的正式探测配置后改为 X240。

## standalone/topo/runs/probe_cert.py


算法 2 逐小时选择是否付费调节负荷。若算例共 D 天，先在 D−k 天的被动读数上用算法 1 得到起始树，再连续探测 k 天。每天根据已有数据提出候选树、比较预测、选择订单，在仿真中施加调节并读回结果。日终比较局部改进的树与算法 1 重跑所得的树，再与仿真真值对照。独立版默认 D=6、k=1，不额外部署设备。


### 模块级代码 ([probe_cert.py:1](../standalone/topo/runs/probe_cert.py#L1))



- [probe_cert.py:91](../standalone/topo/runs/probe_cert.py#L91) `AGG_SHARE = .25        # an hour's orders move at most this share of the feeder's mean absolute net power (order_cap;`: 单小时订单调节量的绝对值之和最多为参考需求的 25%。普通住户和微电网的需求基准分别见 order_cap。
- [probe_cert.py:95](../standalone/topo/runs/probe_cert.py#L95) `SAMPLE_HOURS = (3, 9, 13, 19, 21)   # hours whose orders estimate a day's evidence (day_estimate)`: 用 3、9、13、19、21 时五个代表时刻估计不下单和针对单个问题下单时的平均证据量。
- [probe_cert.py:96](../standalone/topo/runs/probe_cert.py#L96) `Z_DAY = 0.             # dropped (the user, 2026-12-04, D3: "just drop Z and keep kappa_R"): a question is answered`: 当前 Z_DAY 为零。普通问题依据 m 判定，未计量负荷位置依据 m+ln(50) 判定。
- [probe_cert.py:103](../standalone/topo/runs/probe_cert.py#L103) `ORDER_TAN = float(np.tan(np.arccos(.95)))   # orders draw Q at the loads' power factor (the case's 0.95)`: 假定订单功率因数为 0.95，有功调节 u kW 同时带来约 0.329u kvar 的无功调节。
- [probe_cert.py:104](../standalone/topo/runs/probe_cert.py#L104) `ORDER_GAP = .01        # the certified MIQP stops within 1% of its bound ...`: 每次调用整数求解器时，相对最优间隙目标为 1%。实际订单与上界的差距可从小时日志核对。
- [probe_cert.py:105](../standalone/topo/runs/probe_cert.py#L105) `ORDER_SECONDS = 20.    # ... or after 20 s (seed 81: no hour reached a proof in 20-120 s; diagnostics/order_*_bench)`: 全菜单求解的计时目标为 20 秒。六户枚举、模型构造和外部处理另计。
- [probe_cert.py:106](../standalone/topo/runs/probe_cert.py#L106) `KAPPA_MIN = .25        # feedback (step 3b): a question's realised share of the predicted evidence, taken no lower ...`: 将每个问题的证据校准系数下限设为 0.25。
- [probe_cert.py:107](../standalone/topo/runs/probe_cert.py#L107) `CLIMB = 10             # step 1 moves to a better one-edit rival and asks again, at most this many times`: 围绕更低分的候选树重新搜索，最多循环 10 次。
- [probe_cert.py:108](../standalone/topo/runs/probe_cert.py#L108) `LEAD_MARGIN = M        # the hourly leader, which plans the orders and from which every gap is measured, changes only to`: 更换小时领先树时，挑战者的得分须比原领先树低超过 m。
- [probe_cert.py:114](../standalone/topo/runs/probe_cert.py#L114) `ROOT = 2.              # accuracy weights: a moved meter whose cabinet-scale path changes counts this much, any other 1`: 该参数保存在运行设置中。当前每个问题的基础权重均取 1。
- [probe_cert.py:115](../standalone/topo/runs/probe_cert.py#L115) `PASSIVE_HOURS = 168    # PI = "week": the passive hours of pi_R (a week)`: 记录旧版使用的 168 小时时长。当前概率估计采用本探测日的剩余小时数。
- [probe_cert.py:116](../standalone/topo/runs/probe_cert.py#L116) ``NEW_LINE_KIDS = 5      # MIQP's best new line there (`new_lines`; 2026-12-01, the user: test it). Seed 81, M2p_1, 6 + 1: the``: 有至少 5 个子节点的节点，才用节点优化模型寻找一条可能漏掉的线路。
- [probe_cert.py:119](../standalone/topo/runs/probe_cert.py#L119) `SECONDS = node_probe2.SECONDS`: 探测过程中节点问题和线路替代检验的默认时间参数为 60 秒。

### cabinet_lines ([probe_cert.py:123](../standalone/topo/runs/probe_cert.py#L123))



- [probe_cert.py:126](../standalone/topo/runs/probe_cert.py#L126) `return [L for L in tree if sum(set(C) < set(L) for C in tree) >= 2]`: 在现有非平凡线路分组中，包含至少两个严格子分组的线路被列为候选柜线，进一步检查其他分组方式。

### alternatives ([probe_cert.py:129](../standalone/topo/runs/probe_cert.py#L129))


围绕线路 L 生成候选树，依次考虑每个叶子跨越 L 边界的最佳移接、删除 L，以及改变 L 所包含的子节点。建模了未计量负荷时，它也可移接。柜线认证中的逐表计检查只计实测表计。


- [probe_cert.py:134](../standalone/topo/runs/probe_cert.py#L134) `out = {("load" if i == n else f"meter {i}"): T for i, (_, _, T) in meter_moves(model, tree, n, cross=L).items()}`: 对每个可移动叶节点，取一次跨过 L 边界的最佳移接结果。若存在负荷叶，它也可产生候选。
- [probe_cert.py:137](../standalone/topo/runs/probe_cert.py#L137) `parent = min((C for C in fam if set(L) < set(C)), key=len)`: L 的父节点是严格包含 L 的最小分组，也可能是根节点。
- [probe_cert.py:138](../standalone/topo/runs/probe_cert.py#L138) `kids = list(children(fam, model.leaves)[parent])`: 暂时删除 L，再读取父节点当前的直接子节点。
- [probe_cert.py:139](../standalone/topo/runs/probe_cert.py#L139) `chosen = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}`: 记录这些子节点中哪些原先属于 L。
- [probe_cert.py:140](../standalone/topo/runs/probe_cert.py#L140) `out["none"] = rest`: 删除 L 后得到一棵候选树。
- [probe_cert.py:142](../standalone/topo/runs/probe_cert.py#L142) `S = chosen ^ {a}`: 改变一个子节点是否归入 L。
- [probe_cert.py:143](../standalone/topo/runs/probe_cert.py#L143) `if 2 <= len(S) < len(kids):`: 新组合须含至少两个子节点，且小于父节点的全部子节点。
- [probe_cert.py:145](../standalone/topo/runs/probe_cert.py#L145) `other = node_label(model, tree, L, seconds)["other"] if other else None`: 对候选柜线还取节点优化模型在给定时限内找到的其他组合。

### additions ([probe_cert.py:151](../standalone/topo/runs/probe_cert.py#L151))



- [probe_cert.py:158](../standalone/topo/runs/probe_cert.py#L158) `singles = [k[0] for k in kids if len(k) == 1 and k[0] < model.n]`: 从同一节点的直接子节点中选出只有一只实测表的分组。
- [probe_cert.py:161](../standalone/topo/runs/probe_cert.py#L161) `if len(combo) < len(kids) and any(up[i] > 0 for i in combo):`: 枚举由 2 至 4 只表组成的新支线，至少一户有上调空间，且新支线不能等于整个父节点。

### new_lines ([probe_cert.py:166](../standalone/topo/runs/probe_cert.py#L166))



- [probe_cert.py:173](../standalone/topo/runs/probe_cert.py#L173) `if len(kids) < NEW_LINE_KIDS:`: 仅对至少有 5 个子节点的节点启动该搜索。
- [probe_cert.py:175](../standalone/topo/runs/probe_cert.py#L175) `S = node_miqp(model, tree, kids, seconds, start=union_search(model, tree, kids))[0]`: 先以最佳二元组合为起点，逐个增删子节点作局部搜索，再把结果交给有时限的节点混合整数二次规划。

### load_places ([probe_cert.py:181](../standalone/topo/runs/probe_cert.py#L181))



- [probe_cert.py:185](../standalone/topo/runs/probe_cert.py#L185) `if model.leaves == model.n:`: 模型的叶子全部是实测表时，跳过未计量负荷的位置比较。
- [probe_cert.py:189](../standalone/topo/runs/probe_cert.py#L189) `for dest, T in node_probe2.meter_options(tree, model.n, model.leaves)}`: 将未计量负荷移到根节点或现有线路下，生成其他接入位置。

### leaf_flows ([probe_cert.py:192](../standalone/topo/runs/probe_cert.py#L192))



- [probe_cert.py:198](../standalone/topo/runs/probe_cert.py#L198) `uP, uQ = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])`: 根据总表、各表的有功和无功读数以及电压，估计未计量负荷的有功与无功。
- [probe_cert.py:199](../standalone/topo/runs/probe_cert.py#L199) `return np.column_stack([data["P"], uP]), np.column_stack([data["Q"], uQ])`: 把该负荷作为最后一列加入，使预测与评分采用相同的叶子。

### questions ([probe_cert.py:202](../standalone/topo/runs/probe_cert.py#L202))


围绕当前树保留一次结构编辑可得到的候选树。先去重、检查分组是否嵌套或相离，再检查分差门槛。未计量负荷位置使用单独门槛。


- [probe_cert.py:212](../standalone/topo/runs/probe_cert.py#L212) `raise ValueError("questions from a crossing tree")`: 若两个下游分组相交且互不包含，输入树不满足径向网络结构，函数抛出异常。
- [probe_cert.py:216](../standalone/topo/runs/probe_cert.py#L216) `return T not in seen and laminar(T) and score(model, T)-h0 < within+more    # laminar; a crossing one dropped)`: 新候选须尚未出现、线路之间相容、相对当前树的分差小于 within+more。未计量负荷位置通过 more 放宽候选范围。
- [probe_cert.py:218](../standalone/topo/runs/probe_cert.py#L218) `for name, T in load_places(model, tree).items():`: 先加入未计量负荷的其他位置，使它们保留位置问题的名称和门槛。
- [probe_cert.py:224](../standalone/topo/runs/probe_cert.py#L224) `if not 2 <= len(L) < model.leaves:`: 逐线考虑含 2 至全部叶子数减 1 个叶子的分组。
- [probe_cert.py:226](../standalone/topo/runs/probe_cert.py#L226) `for name, T in alternatives(model, tree, L, seconds, other=L in cabinets).items():`: 每条线路都生成局部替代，候选柜线再加入节点模型找到的另一组合。
- [probe_cert.py:232](../standalone/topo/runs/probe_cert.py#L232) `meters[f"L{c} {name}"] = int(name.split()[1])`: 对移动单只表的候选树，另存相应表号。
- [probe_cert.py:234](../standalone/topo/runs/probe_cert.py#L234) `for name, T in additions(model, tree, up).items():`: 加入同一节点下若干单表可能共用的漏检支线。
- [probe_cert.py:238](../standalone/topo/runs/probe_cert.py#L238) `for name, T in new_lines(model, tree, seconds).items():`: 加入较宽节点上找到的候选新线。是否确实存在仍待观测判断。

### order_cap ([probe_cert.py:245](../standalone/topo/runs/probe_cert.py#L245))



- [probe_cert.py:252](../standalone/topo/runs/probe_cert.py#L252) `return AGG_SHARE*float(f.demand(0)[0][:4*f.hours].sum(axis=1).mean())`: 微电网算例取光伏和电池作用前总需求的全时段均值，再乘 25%。仿真使用了探测日的毛负荷，实际在线使用需预先给定该基准。
- [probe_cert.py:253](../standalone/topo/runs/probe_cert.py#L253) `return AGG_SHARE*float(np.abs(data["P"]).mean(axis=0).sum())`: 普通住户使用已有各表有功功率绝对值的时间均值，跨表相加后乘 25%。

### target ([probe_cert.py:256](../standalone/topo/runs/probe_cert.py#L256))



- [probe_cert.py:259](../standalone/topo/runs/probe_cert.py#L259) `return PLACE_MARGIN if k.startswith("load") else M`: 普通问题的分差门槛为 m=4.6。未计量负荷位置的问题取 m+ln(50)，约为 8.51。

### margin ([probe_cert.py:262](../standalone/topo/runs/probe_cert.py#L262))


一个问题的分差达到其门槛便停止为它下单。Z_DAY=0 时，剩余时长不改变这个门槛。


- [probe_cert.py:265](../standalone/topo/runs/probe_cert.py#L265) `E = max(rate, 0.)*hours_left`: 根据被动观测每小时的预测证据量，估算日内剩余的被动证据总量。
- [probe_cert.py:266](../standalone/topo/runs/probe_cert.py#L266) `return aim+max(0., Z_DAY*math.sqrt(2*E)-E)`: 当前 Z_DAY=0，返回值等于 aim，即该类问题的门槛。

### passive_rate ([probe_cert.py:269](../standalone/topo/runs/probe_cert.py#L269))



- [probe_cert.py:274](../standalone/topo/runs/probe_cert.py#L274) `fc = dict(probe.forecast(data, *leaf_flows(data, model), first_hour+h), tan=ORDER_TAN)`: 用已有同一时刻的历史读数预测一个代表小时，并附上调节时的无功与有功之比。
- [probe_cert.py:275](../standalone/topo/runs/probe_cert.py#L275) `pl = probe.prediction(model, trees[lead], fc)`: 计算领先树对该小时的预测。
- [probe_cert.py:277](../standalone/topo/runs/probe_cert.py#L277) `d, _, W = probe.separation(pl, probe.prediction(model, trees[k], fc), model.sigma2)`: 两棵树的预测之差为 d，W 按预测差的协方差对各方向加权。
- [probe_cert.py:278](../standalone/topo/runs/probe_cert.py#L278) `rate[k] += float(d@W@d)/2/len(SAMPLE_HOURS)`: 零订单时，每个代表小时的期望证据为 dᵀWd/2。取五个代表小时的均值。

### day_estimate ([probe_cert.py:282](../standalone/topo/runs/probe_cert.py#L282))



- [probe_cert.py:290](../standalone/topo/runs/probe_cert.py#L290) `case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k]}, forecast=fc, up=up, down=down,`: 构造仅针对问题 k 的小时采购问题。
- [probe_cert.py:292](../standalone/topo/runs/probe_cert.py#L292) `_, u, _ = shortlist_exact(case, budget)`: 在筛出的至多 6 户及其离散报价中枚举，选择此问题的最佳订单。
- [probe_cert.py:294](../standalone/topo/runs/probe_cert.py#L294) `total += float((d+G@u)@W@(d+G@u))/2`: 订单 u 将预测差从 d 变成 d+Gu。按不确定性加权的平方差除以 2 得到该小时的期望证据。
- [probe_cert.py:295](../standalone/topo/runs/probe_cert.py#L295) `return 24*total/len(SAMPLE_HOURS)`: 将代表小时的平均值乘以 24，得到全天估计。

### order_rate ([probe_cert.py:298](../standalone/topo/runs/probe_cert.py#L298))



- [probe_cert.py:303](../standalone/topo/runs/probe_cert.py#L303) `return day_estimate(model, trees, lead, k, M-delta, data, first_hour, up, down, cap, budget)/24`: 将日证据量除以 24，得到持续针对这一问题下单时的每小时估计，供日终判定概率使用。

### evidence ([probe_cert.py:307](../standalone/topo/runs/probe_cert.py#L307))



- [probe_cert.py:309](../standalone/topo/runs/probe_cert.py#L309) `return {k: float((d+G@u)@W@(d+G@u))/2 for k, (d, G, W) in seps.items()}`: 对每棵竞争树分别计算订单 u 下的期望证据，用于下一小时的反馈校准。

### settled_by_end ([probe_cert.py:312](../standalone/topo/runs/probe_cert.py#L312))


给定当前分差、每小时证据及剩余时长，由正态近似估计日终达到对应门槛的概率。


- [probe_cert.py:318](../standalone/topo/runs/probe_cert.py#L318) `return float(gap >= aim)`: 当预测的新增证据为零时，直接判断当前分差是否达标。
- [probe_cert.py:319](../standalone/topo/runs/probe_cert.py#L319) `return .5*(1+math.erf((gap+E-aim)/math.sqrt(4*E)))`: 设剩余证据总量为 E，假设分差新增量均值为 E、方差为 2E，计算日终越过门槛的概率。

### odds ([probe_cert.py:322](../standalone/topo/runs/probe_cert.py#L322))



- [probe_cert.py:329](../standalone/topo/runs/probe_cert.py#L329) `g = H[k]-H[lead]`: 问题 k 的分差为竞争树得分减去领先树得分。正值表示领先树得分更低。
- [probe_cert.py:333](../standalone/topo/runs/probe_cert.py#L333) `pi = settled_by_end(g, rate[k], hours, target(k))`: 将校准后的被动证据率代入，得到余下小时均不下单时的日终达标概率 π。
- [probe_cert.py:334](../standalone/topo/runs/probe_cert.py#L334) `out[k] = 1./(1.+math.exp(min(50., g))), pi`: 对两棵树之间的分差作逻辑变换，给出比较中竞争树的相对权重 p。它是算法使用的两树模型量，未作外部概率校准。

### probing_settles ([probe_cert.py:338](../standalone/topo/runs/probe_cert.py#L338))



- [probe_cert.py:344](../standalone/topo/runs/probe_cert.py#L344) `return {k: settled_by_end(H[k]-H[lead], reach[k], hours, target(k)) if k in reach else 1. for k in delta}`: 用针对该问题下单的校准后证据率估计日终达标概率 φ。

### question_weights ([probe_cert.py:347](../standalone/topo/runs/probe_cert.py#L347))


每小时根据当前分差和剩余时长重算未决问题在采购目标中的权重。


- [probe_cert.py:354](../standalone/topo/runs/probe_cert.py#L354) `phi = probing_settles(H, lead, delta, reach, hours)`: 估计针对各问题下单时的日终达标概率。
- [probe_cert.py:357](../standalone/topo/runs/probe_cert.py#L357) `a_r = 1.`: 每个问题的基础影响量设为 1。
- [probe_cert.py:358](../standalone/topo/runs/probe_cert.py#L358) `out[k] = a_r*2*p*max(0., phi[k]-pi)/n*M/max(delta[k], .1)`: 权重为 2p·max(φ−π,0)·m/[n·max(δ,0.1)]。下单相对被动观测带来的预测达标概率越大、剩余分差越小，权重越高。n 为实测表数。

### order ([probe_cert.py:362](../standalone/topo/runs/probe_cert.py#L362))


有未决问题且有剩余预算时，在本小时的离散调节菜单内搜索可行订单。限时结束时，使用已找到的最好方案及可用的上界。


- [probe_cert.py:368](../standalone/topo/runs/probe_cert.py#L368) `case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc, up=up,`: 将领先树、各个未决对手的预测、当时负荷预测及可调容量组合起来，交给本小时的订单求解器。
- [probe_cert.py:371](../standalone/topo/runs/probe_cert.py#L371) `J0, u0, _ = shortlist_exact(case, budget)`: 先在筛出的至多 6 户中枚举，得到可用订单和净收益，作为全菜单求解的起点。
- [probe_cert.py:373](../standalone/topo/runs/probe_cert.py#L373) `J, u, _, bound, status = order_miqp(case, budget, seconds=ORDER_SECONDS, start=u0, gap=ORDER_GAP)`: 在全部合格离散报价上求解，用求得的可行订单、重算的收益、求解上界和状态评估结果。
- [probe_cert.py:374](../standalone/topo/runs/probe_cert.py#L374) `if J0 >= J:`: 比较重算后的净收益。相等时保留六户枚举的订单。
- [probe_cert.py:377](../standalone/topo/runs/probe_cert.py#L377) `return (u if J > 0 and np.any(u) else None), info`: 只有净收益为正且调节量非零时下单，否则本小时被动观测。

### cost_of ([probe_cert.py:380](../standalone/topo/runs/probe_cert.py#L380))



- [probe_cert.py:383](../standalone/topo/runs/probe_cert.py#L383) `return float(np.sum(np.where(u > 0, ps.price_up, ps.price_down)*np.abs(u)))*BASE_KW`: 按增负荷和减负荷分别计价。订单持续一小时，将标幺功率乘以基准功率即可按 kWh 收费。

### kappa_of ([probe_cert.py:387](../standalone/topo/runs/probe_cert.py#L387))


校准系数 κ 估计树之间实际出现的分差变化占预测证据的比例。累计每小时的分差变化 S 和预测证据 E。累计开始时对领先树正确与竞争树正确赋相同权重。


- [probe_cert.py:401](../standalone/topo/runs/probe_cert.py#L401) `K = np.linspace(0., 2., 401)`: 在 [0,2] 的 401 个等距点上计算 κ 的后验分布。
- [probe_cert.py:402](../standalone/topo/runs/probe_cert.py#L402) `base = -(K-1)**2/2-K**2*max(predicted, 0.)/4`: 合并均值为 1、方差为 1 的先验和两种证据方向共有的二次项。
- [probe_cert.py:403](../standalone/topo/runs/probe_cert.py#L403) `log_post = base+K*realised/2`: 先计算领先树正确、分差平均增加 κE 时的对数权重。
- [probe_cert.py:405](../standalone/topo/runs/probe_cert.py#L405) `log_post = np.logaddexp(math.log1p(-p0)+log_post, math.log(p0)+base-K*realised/2)`: 再混入竞争树正确、分差平均减少 κE 的情形，以便两个方向的有效证据都参与校准。
- [probe_cert.py:407](../standalone/topo/runs/probe_cert.py#L407) `return min(1., max(KAPPA_MIN, float((w*K).sum()/w.sum())))`: 取后验加权均值，再限制在 [0.25,1]。

### shrink ([probe_cert.py:410](../standalone/topo/runs/probe_cert.py#L410))



- [probe_cert.py:414](../standalone/topo/runs/probe_cert.py#L414) `return dict(rival, s=lead["s"]+a*(rival["s"]-lead["s"]), ds=lead["ds"]+a*(rival["ds"]-lead["ds"]))`: 评分预测及其灵敏度差乘以 √κ，所得平方分离度乘以 κ。电压带检查仍用原电压预测。

### climb ([probe_cert.py:417](../standalone/topo/runs/probe_cert.py#L417))



- [probe_cert.py:424](../standalone/topo/runs/probe_cert.py#L424) `tree, _ = polish(model, tree, model.n, max(step, 1e-3))`: 优先移接使得分下降最多的叶子，且每次降幅须严格大于 m。
- [probe_cert.py:425](../standalone/topo/runs/probe_cert.py#L425) `trees, meters = questions(model, tree, seconds, within=M+Z_DAY**2/2, up=up)`: 在当前树的一次编辑邻域中收集候选。Z_DAY=0 时普通分差门槛就是 m，负荷位置另用其专门门槛。
- [probe_cert.py:428](../standalone/topo/runs/probe_cert.py#L428) `if best == "T" or H["T"]-H[best] < step:`: 当前树已是最低分，或最优候选改善不足 m 时结束搜索。
- [probe_cert.py:430](../standalone/topo/runs/probe_cert.py#L430) `tree = trees[best]`: 否则把该候选设为下一轮起点。若恰在第 10 轮选中它，循环直接结束，返回的 trees 仍是这一轮更新前的集合。

### ask ([probe_cert.py:434](../standalone/topo/runs/probe_cert.py#L434))


根据当前树、已有读数和剩余时长，重建本轮要区分的树。


- [probe_cert.py:439](../standalone/topo/runs/probe_cert.py#L439) `trees, meters, H = climb(model, tree, seconds, up)`: 先局部改进当前树，再生成其邻域内的竞争树及对应分数。
- [probe_cert.py:443](../standalone/topo/runs/probe_cert.py#L443) `trees[f"led {j}"] = T`: 将当日先前领先过、结构合法且尚未包含的树加入候选。
- [probe_cert.py:445](../standalone/topo/runs/probe_cert.py#L445) `rate = passive_rate(model, trees, "T", [k for k in trees if k != "T"], data, first_hour)`: 分别估计被动观测对每个问题每小时能提供多少证据。
- [probe_cert.py:446](../standalone/topo/runs/probe_cert.py#L446) `trees = {k: T for k, T in trees.items() if k == "T" or H[k]-H["T"] < margin(rate[k], hours_left, target(k))}`: 保留当前树和分差严格低于各自门槛的竞争树。

### probe_day ([probe_cert.py:450](../standalone/topo/runs/probe_cert.py#L450))


输入起始树与已有读数，模拟连续 24 个小时。返回更新后的读数、逐小时日志、候选问题概况及日末领先树。


- [probe_cert.py:457](../standalone/topo/runs/probe_cert.py#L457) `raise ValueError("crossing start tree: not a network, the day is abandoned")`: 起始树有交叉分组时中止当天模拟。
- [probe_cert.py:458](../standalone/topo/runs/probe_cert.py#L458) `model, load = model_of(data)`: 用探测日开始前的数据判断是否对未计量负荷建模。
- [probe_cert.py:459](../standalone/topo/runs/probe_cert.py#L459) `if not load and any(max(C) >= model.n for C in tree):      # the start tree holds the load: keep it modelled`: 若起始树已含该负荷，保留其叶子。当天各小时的模型沿用同一叶子集合。
- [probe_cert.py:462](../standalone/topo/runs/probe_cert.py#L462) `up, down = node_probe.participants(f)`: 读取每只表所对应参与者的上调、下调空间，单位为标幺值。
- [probe_cert.py:463](../standalone/topo/runs/probe_cert.py#L463) `trees, meters, rate = ask(model, tree, data, first_hour, 24, seconds, up=up)`: 生成初始问题并预估被动证据率。
- [probe_cert.py:467](../standalone/topo/runs/probe_cert.py#L467) `cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]      # CNY (main_cases' --budget)`: 当前设置的采购上限为每小时 2,000 元、每天 30,000 元。
- [probe_cert.py:474](../standalone/topo/runs/probe_cert.py#L474) `fit = hour_fit(model, trees[lead]) if log else None             # logged only (the model check's z)`: 每小时根据已有读数重建模型、重新评分。上一小时的拟合统计量用于记录，不控制是否下单。
- [probe_cert.py:476](../standalone/topo/runs/probe_cert.py#L476) `prev, best = lead, min(H, key=H.get)`: 保存旧领先树，并选出当前候选中得分最低者。
- [probe_cert.py:477](../standalone/topo/runs/probe_cert.py#L477) `lead = best if H[best] < H[prev]-LEAD_MARGIN else prev          # a new leader only by LEAD_MARGIN (m)`: 最低分比旧领先树低超过 m 才更换领先树。
- [probe_cert.py:478](../standalone/topo/runs/probe_cert.py#L478) `asked = lead != "T" and H["T"]-H[lead] >= M`: 当新领先树相对产生这批问题的树至少改善 m 时，请求重建问题。
- [probe_cert.py:481](../standalone/topo/runs/probe_cert.py#L481) `trees, _, rate = ask(model, trees[lead], data, first_hour, 24-h, seconds, up=up, led=led)   # were built`: 从新树周围生成下一批候选，重置校准累积量与下单证据率缓存。
- [probe_cert.py:486](../standalone/topo/runs/probe_cert.py#L486) `elif lead != prev:                              # a new leader within the same questions: the sums restart`: 若只更换领先树而不重建问题，也要清空校准值。当前更换门槛为 m，这个备用分支通常不进入。
- [probe_cert.py:491](../standalone/topo/runs/probe_cert.py#L491) `a[0], a[1] = a[0]+H[k]-H[lead]-g, a[1]+e`: 累加上小时实际分差变化和预测证据。第三个量保留累计开始时的对称初始权重 0.5。
- [probe_cert.py:495](../standalone/topo/runs/probe_cert.py#L495) `kappa = {k: kappa_of(*acc[k]) if k in acc else 1. for k in trees if k != lead}`: 已积累反馈时估计 κ。新问题的初值为 1。
- [probe_cert.py:496](../standalone/topo/runs/probe_cert.py#L496) `need = {k: margin(kappa[k]*rates[lead][k], 24-h, target(k)) for k in trees if k != lead}`: 为每个问题取得当前判定门槛。Z_DAY=0 时仅由问题类别决定。
- [probe_cert.py:497](../standalone/topo/runs/probe_cert.py#L497) `delta = {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}`: 筛出分差未达门槛的问题，并计算仍缺的证据量 δ。
- [probe_cert.py:501](../standalone/topo/runs/probe_cert.py#L501) `u, budget = None, min(cap_hour, cap_day-spent)`: 本小时可用预算取小时上限和当日剩余额度的较小值。
- [probe_cert.py:505](../standalone/topo/runs/probe_cert.py#L505) `felt = {lead: pred[lead], **{k: shrink(pred[lead], pred[k], kappa[k]) for k in delta}}`: 对每棵竞争树应用 κ 校准，得到采购优化使用的评分预测。
- [probe_cert.py:510](../standalone/topo/runs/probe_cert.py#L510) `have[k] = order_rate(model, trees, lead, k, delta[k], data, first_hour, up, down, cap, cap_hour)`: 在当前领先树和问题集合下，问题首次打开时估计其专门下单的证据率，随后复用。
- [probe_cert.py:511](../standalone/topo/runs/probe_cert.py#L511) `reach = {k: kappa[k]*have[k] for k in delta}`: 用当小时的 κ 缩放缓存的下单证据率。
- [probe_cert.py:513](../standalone/topo/runs/probe_cert.py#L513) `weight = question_weights(trees, lead, H, delta, model.n, felt_rate, 24-h, reach)`: 由被动和下单两种证据率、剩余时长与分差计算本小时的权重。
- [probe_cert.py:514](../standalone/topo/runs/probe_cert.py#L514) `u, info = order(model, felt, lead, delta, fc, up, down, cap, budget, weight)`: 在当前现金和功率限制下求订单，同时取得求解记录。
- [probe_cert.py:522](../standalone/topo/runs/probe_cert.py#L522) `last = {k: (H[k]-H[lead], e[k]) for k in delta}`: 保存当前分差和该订单下未经缩放的预测证据，供下小时与实际变化比较。
- [probe_cert.py:530](../standalone/topo/runs/probe_cert.py#L530) `data = join(data, sim.hours(first_hour+h, 1, u, None if u is None else ORDER_TAN*u))`: 仿真器对本小时施加有功和配套无功调节，再把这一小时的表计读数追加到数据中。
- [probe_cert.py:533](../standalone/topo/runs/probe_cert.py#L533) `top = min(H, key=H.get)`: 用含当日最后一小时的全部读数选出最低分候选。
- [probe_cert.py:534](../standalone/topo/runs/probe_cert.py#L534) `lead = top if H[top] < H[lead]-LEAD_MARGIN else lead                # the day's leader changes by LEAD_MARGIN too`: 当天最后一次更换领先树也要求得分改善严格超过 m。
- [probe_cert.py:539](../standalone/topo/runs/probe_cert.py#L539) `return data, log, targets, trees[lead]`: 将累计数据和日末领先树交给日终重估，同时返回诊断记录。

### run_switches ([probe_cert.py:542](../standalone/topo/runs/probe_cert.py#L542))



- [probe_cert.py:548](../standalone/topo/runs/probe_cert.py#L548) `return dict(code=code_version(), steady=True, lead_margin=LEAD_MARGIN, new_lines=True, end_climb=True, stakes=True, weights='accuracy', a_r='one', root=ROOT,`: 把提交版本、领先树更换门槛以及当日使用的探测开关等设置写入运行记录。
- [probe_cert.py:552](../standalone/topo/runs/probe_cert.py#L552) `refit=dict(labels=st.labels, first_votes=st.first_votes, first_seconds=st.first_seconds,`: 保存主动探测过程中用于重跑算法 1 的设置。独立入口 configure 使用 X240。

### split_rung ([probe_cert.py:557](../standalone/topo/runs/probe_cert.py#L557))


总长 D 天时，前 D−k 天只观测，最后 k 天主动探测。同一仿真器贯穿全程。


- [probe_cert.py:562](../standalone/topo/runs/probe_cert.py#L562) `start = f.hours-24*k`: 总小时数减去 24k，得到起始阶段的被动小时数。
- [probe_cert.py:563](../standalone/topo/runs/probe_cert.py#L563) `data = sim.hours(0, start)`: 用仿真器生成这一阶段的被动读数。
- [probe_cert.py:564](../standalone/topo/runs/probe_cert.py#L564) `tree, model, moves, _ = node_probe2.refit(data, seconds)`: 在初始被动读数上运行算法 1，得到开始探测时的树。
- [probe_cert.py:565](../standalone/topo/runs/probe_cert.py#L565) `split = dict(start=dict(**outcome(model, tree, f, seconds), moves=moves), days=[], switches=run_switches())`: 把初始树与仿真真值对照，保存起始指标，另建逐日记录。
- [probe_cert.py:567](../standalone/topo/runs/probe_cert.py#L567) `data, tree, day = probing_day(f, sim, data, tree, start+24*d, d+1, seconds)`: 每个探测日从前一天结束时的树和累计数据继续运行。

### day_end ([probe_cert.py:573](../standalone/topo/runs/probe_cert.py#L573))


日终重新利用截至当日的全部读数决定最终树。


- [probe_cert.py:581](../standalone/topo/runs/probe_cert.py#L581) `climbed = climb(model, lead, seconds, node_probe.participants(f)[0])[0]["T"]`: 围绕日末领先树作一次可含多轮的局部搜索。
- [probe_cert.py:583](../standalone/topo/runs/probe_cert.py#L583) `tree, model, moves, kept = node_probe2.refit(data, seconds, prev=lead)`: 重跑算法 1，并对日末候选也做根部替换、移接与剪枝。只有重跑结果的得分比处理后的候选低超过 m，才用它替换候选。

### probing_day ([probe_cert.py:587](../standalone/topo/runs/probe_cert.py#L587))



- [probe_cert.py:590](../standalone/topo/runs/probe_cert.py#L590) `data, log, targets, lead = probe_day(f, sim, data, tree, first_hour, seconds)`: 运行 24 个闭环小时，获取日末数据、小时日志与领先树。
- [probe_cert.py:591](../standalone/topo/runs/probe_cert.py#L591) `tree, model, moves, kept, targets["climbed"] = day_end(f, data, lead, seconds)`: 用日终比较选出最终树，同时记录保留了哪一路候选。
- [probe_cert.py:593](../standalone/topo/runs/probe_cert.py#L593) `return data, tree, dict(day=d, **outcome(model, tree, f, seconds), targets=targets, moves=moves, kept=kept,`: 每日记录含与真值的对照、当天花费、下单小时数、参与户次、调节电量和逐小时日志。run_case 的精简 JSON 仅保留最后一天的部分字段。

## standalone/topo/runs/probe_order_exact.py


在有限报价菜单上选择本小时的订单。先在筛出的 6 户以内枚举全部允许的组合，将最佳方案作为全菜单整数优化的初值。后者返回可行订单的实际净收益和目标上界，两者决定可证明的精度。


### 模块级代码 ([probe_order_exact.py:1](../standalone/topo/runs/probe_order_exact.py#L1))



- [probe_order_exact.py:19](../standalone/topo/runs/probe_order_exact.py#L19) `HOMES = 12`: 一小时内最多向 12 户采购调节。
- [probe_order_exact.py:20](../standalone/topo/runs/probe_order_exact.py#L20) `BATCH = 8192`: 每批最多枚举 8,192 个报价组合。
- [probe_order_exact.py:132](../standalone/topo/runs/probe_order_exact.py#L132) `KAPPA_CONCAVE = .5    # kappa(delta, .) is concave on (0, inf) iff delta >= 1/2: kappa'' = phi(b)/(4 sqrt q) [1/q -`: δ≥0.5 时，截断期望证据 κ(δ,q) 关于分离度 q 为凹函数，可以用切线构造上界。

### expected_gain ([probe_order_exact.py:23](../standalone/topo/runs/probe_order_exact.py#L23))


批量计算期望有效证据。若新增证据 Z 服从均值为 q/2、方差为 q 的正态分布，只把 Z 超过尚缺证据 δ 的部分截掉，目标项就是 E[min(δ,Z)]。


- [probe_order_exact.py:27](../standalone/topo/runs/probe_order_exact.py#L27) `a = np.divide(q/2-delta, s, out=np.zeros_like(q), where=s > 0.)`: 用标准差 √q 归一化均值与上限 δ 的距离，并单独处理 q=0。
- [probe_order_exact.py:28](../standalone/topo/runs/probe_order_exact.py#L28) `value = q/2-(q/2-delta)*ndtr(a)-s*np.exp(-a*a/2)/math.sqrt(2*math.pi)`: 用正态分布的累积分布函数和密度计算截断期望。
- [probe_order_exact.py:29](../standalone/topo/runs/probe_order_exact.py#L29) `return np.where(s > 0., value, min(delta, 0.))`: 当 q=0 时，新增证据为零。对未决问题 δ>0，期望有效证据同样为零。

### menu ([probe_order_exact.py:32](../standalone/topo/runs/probe_order_exact.py#L32))



- [probe_order_exact.py:35](../standalone/topo/runs/probe_order_exact.py#L35) `for i, a, c in probe.feasible_blocks(case.model, case.lead, case.rivals, case.forecast,`: 针对各户的上下调方向，在其可行区间内取四档，计算每档的调节量与费用。
- [probe_order_exact.py:37](../standalone/topo/runs/probe_order_exact.py#L37) `groups[i].append((a, c))`: 按户保存选项，每户都可选零调节、零费用。

### predictions ([probe_order_exact.py:41](../standalone/topo/runs/probe_order_exact.py#L41))



- [probe_order_exact.py:45](../standalone/topo/runs/probe_order_exact.py#L45) `low, high = root-(ps.band[1]-ps.z*sv)**2, root-(ps.band[0]+ps.z*sv)**2`: 将电压幅值带向内收紧 z 个估计标准差，再转换成评分所用的平方电压差区间。
- [probe_order_exact.py:47](../standalone/topo/runs/probe_order_exact.py#L47) `ys = np.concatenate([tree["y"] for tree in trees])`: 拼接全部待比较树对本小时各表平方电压差的预测。
- [probe_order_exact.py:48](../standalone/topo/runs/probe_order_exact.py#L48) `dy = np.vstack([tree["dy"] for tree in trees])`: 同样拼接订单对各表平方电压差的灵敏度。

### weight ([probe_order_exact.py:52](../standalone/topo/runs/probe_order_exact.py#L52))



- [probe_order_exact.py:54](../standalone/topo/runs/probe_order_exact.py#L54) `return getattr(case, "weight", {}).get(k, 1.)`: 取该问题在采购目标中的权重。未显式提供时取 1。

### exact ([probe_order_exact.py:57](../standalone/topo/runs/probe_order_exact.py#L57))


分批检查当前菜单的所有整套报价，筛去违规组合，再按实际目标值择优。零订单作为比较基准保留。


- [probe_order_exact.py:63](../standalone/topo/runs/probe_order_exact.py#L63) `total = math.prod(dims)`: 各户选项数的乘积即为枚举的组合数。
- [probe_order_exact.py:69](../standalone/topo/runs/probe_order_exact.py#L69) `terms = [(weight(case, k), M-case.now[k]["high"], *probe.separation(case.lead, rival, case.model.sigma2))`: 对每棵竞争树预存权重、证据缺口，以及预测差 d、调节灵敏度差 G 和精度矩阵 W。
- [probe_order_exact.py:75](../standalone/topo/runs/probe_order_exact.py#L75) `allowed = ((c <= budget+1e-9)`: 筛去超出本小时预算的组合。
- [probe_order_exact.py:76](../standalone/topo/runs/probe_order_exact.py#L76) `& (np.abs(u).sum(1) <= case.max_total+1e-12)`: 筛去各户调节功率绝对值之和超限的组合。
- [probe_order_exact.py:77](../standalone/topo/runs/probe_order_exact.py#L77) `& (np.count_nonzero(u, axis=1) <= HOMES)`: 筛去参与户数超过上限的组合。
- [probe_order_exact.py:78](../standalone/topo/runs/probe_order_exact.py#L78) `& (case.forecast["pcc"]+u.sum(1) <= ps.transformer))`: 筛去使总表预测有功加净调节量超过变压器上限的组合。
- [probe_order_exact.py:81](../standalone/topo/runs/probe_order_exact.py#L81) `allowed = np.all((v >= low) & (v <= high), axis=1)`: 仅保留在各候选树预测下、所有表计电压均落在收紧区间内的非零订单。
- [probe_order_exact.py:90](../standalone/topo/runs/probe_order_exact.py#L90) `value += ps.psi*w*(expected_gain(delta, q)-probe.kappa(delta, float(d@W@d)))`: 将调节相对零订单增加的期望证据按权重和单价折算，再扣除订单费用，得到净收益 J。

### order_value ([probe_order_exact.py:99](../standalone/topo/runs/probe_order_exact.py#L99))



- [probe_order_exact.py:105](../standalone/topo/runs/probe_order_exact.py#L105) `gain += weight(case, k)*(probe.term(case.now[k], float(z@W@z), M, node_probe.PS.variant)`: 对单个订单重算相对于被动观测的证据收益并折算成金额。此函数返回扣费前收益，调用方另扣采购费用。

### shortlist_exact ([probe_order_exact.py:110](../standalone/topo/runs/probe_order_exact.py#L110))



- [probe_order_exact.py:123](../standalone/topo/runs/probe_order_exact.py#L123) `best[i] = max(best.get(i, -math.inf), order_value(case, u))`: 对每户取其最佳单独报价的证据收益，筛选时暂不扣费。
- [probe_order_exact.py:124](../standalone/topo/runs/probe_order_exact.py#L124) `keep = sorted(best, key=best.get, reverse=True)[:K]`: 当户数超过 K 时，按上述收益选出最多 K=6 户。
- [probe_order_exact.py:127](../standalone/topo/runs/probe_order_exact.py#L127) `case = SimpleNamespace(**{**vars(case), "up": case.up*mask, "down": case.down*mask})`: 把其他户的可调空间置零，将后续枚举限定在短名单内。
- [probe_order_exact.py:128](../standalone/topo/runs/probe_order_exact.py#L128) `j, u, c, *_ = exact(case, budget)`: 对缩小后的菜单求精确最优，输出净收益、订单向量和费用。

### kappa_slope ([probe_order_exact.py:136](../standalone/topo/runs/probe_order_exact.py#L136))



- [probe_order_exact.py:139](../standalone/topo/runs/probe_order_exact.py#L139) `return .5*ndtr(b)-math.exp(-b*b/2)/math.sqrt(2*math.pi)/(2*math.sqrt(q))`: 计算 κ 对 q 的导数，用于构造切线上界。

### kappa_bends ([probe_order_exact.py:142](../standalone/topo/runs/probe_order_exact.py#L142))



- [probe_order_exact.py:147](../standalone/topo/runs/probe_order_exact.py#L147) `return max(1-r, 0.)**2, (1+r)**2`: 当 δ<0.5 时，计算 κ 曲率改变的两个分界值。区间内为凸，两侧为凹。

### kappa_upper ([probe_order_exact.py:150](../standalone/topo/runs/probe_order_exact.py#L150))


对凹段取切线，对凸段取弦线，构造 κ 的分段线性上界，并使上界在指定接触点等于函数值。


- [probe_order_exact.py:175](../standalone/topo/runs/probe_order_exact.py#L175) `pts = tangents(left)+[(t, f(t)) for t in mid[1:]]+tangents(right)[1:]`: 依次拼接左侧切线段、中间弦线段和右侧切线段的折点。

### order_miqp ([probe_order_exact.py:179](../standalone/topo/runs/probe_order_exact.py#L179))


每个报价对应一个是否采购的二元变量。各竞争树的分离度是这些变量的二次函数，用 κ 的上界替代原证据收益，逐轮在当前订单处加密上界。运行受时间、整数求解间隙和最多 12 轮细化限制。


- [probe_order_exact.py:208](../standalone/topo/runs/probe_order_exact.py#L208) `x = m.addMVar(N, vtype=gp.GRB.BINARY)`: 为每项非零报价建立一个二元变量。
- [probe_order_exact.py:211](../standalone/topo/runs/probe_order_exact.py#L211) `m.addConstr(gp.quicksum(x[k] for k, o in enumerate(offers) if o[0] == i) <= 1)`: 每户至多选择一档报价。
- [probe_order_exact.py:212](../standalone/topo/runs/probe_order_exact.py#L212) `m.addConstr(x.sum() <= HOMES*buy[0])`: 有采购时启用 buy 变量，并限制同一小时内的参与户数。
- [probe_order_exact.py:213](../standalone/topo/runs/probe_order_exact.py#L213) `m.addConstr(cost@x <= budget)`: 所选报价总费用不得超过本小时可用的人民币预算。
- [probe_order_exact.py:214](../standalone/topo/runs/probe_order_exact.py#L214) `m.addConstr(np.abs(P).sum(0)@x <= case.max_total)`: 各调节量绝对值之和不得超过功率上限。
- [probe_order_exact.py:215](../standalone/topo/runs/probe_order_exact.py#L215) `m.addConstr(P.sum(0)@x <= ps.transformer-case.forecast["pcc"])`: 各户净调节量受预测总表进口功率与变压器容量之差限制。
- [probe_order_exact.py:220](../standalone/topo/runs/probe_order_exact.py#L220) `m.addConstr(D@x-B@buy >= low-y-big)        # the band binds only when something is bought`: 用大常数约束在买入报价时启用所有候选树的电压带限制。零订单可免于这项电压检验。
- [probe_order_exact.py:227](../standalone/topo/runs/probe_order_exact.py#L227) `delta = M-case.now[k_name]["high"]`: 从问题状态恢复当前尚缺的证据量 δ。
- [probe_order_exact.py:234](../standalone/topo/runs/probe_order_exact.py#L234) `m.addConstr(t <= delta)`: 有效证据的收益项最多计到该问题的缺口。
- [probe_order_exact.py:238](../standalone/topo/runs/probe_order_exact.py#L238) `m.addConstr(q <= c0+lin@x+x@H@x)`: δ≥0.5 时，令辅助量 q 不超过由订单决定的二次分离度，利用此区间 κ 的单调性构造上界模型。
- [probe_order_exact.py:240](../standalone/topo/runs/probe_order_exact.py#L240) `m.addConstr(t <= probe.kappa(delta, qk)+kappa_slope(delta, qk)*(q-qk))`: 在初始的 40 个采样点添加切线，以其最小值约束证据项。
- [probe_order_exact.py:246](../standalone/topo/runs/probe_order_exact.py#L246) `pwl = [grid, up, top, m.addGenConstrPWL(q, up, *kappa_upper(delta, grid, top))]`: δ<0.5 时，使用覆盖各曲率区间的分段线性上界。
- [probe_order_exact.py:248](../standalone/topo/runs/probe_order_exact.py#L248) `obj = obj+ps.psi*weight(case, k_name)*t`: 将该问题的加权证据收益加入目标。
- [probe_order_exact.py:250](../standalone/topo/runs/probe_order_exact.py#L250) `m.setObjective(obj-base, gp.GRB.MAXIMIZE)`: 扣除采购费用和无订单时的证据收益，最大化净收益的上界。
- [probe_order_exact.py:256](../standalone/topo/runs/probe_order_exact.py#L256) `x.Start = x0`: 将六户短名单得到的非零报价组合传作整数初值。
- [probe_order_exact.py:260](../standalone/topo/runs/probe_order_exact.py#L260) `m.Params.TimeLimit = max(1., seconds-(time.perf_counter()-t0))`: 默认在细化轮次之间分配 20 秒，每轮至少给求解器 1 秒。总墙钟时间还包括建模、初值与后处理。
- [probe_order_exact.py:268](../standalone/topo/runs/probe_order_exact.py#L268) `if t.X <= probe.kappa(delta, qs)+1e-6:`: 在当前订单处比较上界给出的证据项与真实 κ，容差为 10⁻⁶。
- [probe_order_exact.py:271](../standalone/topo/runs/probe_order_exact.py#L271) `m.addConstr(t <= probe.kappa(delta, qs)+kappa_slope(delta, qs)*(q-qs))`: 若切线近似仍高估，则在当前订单对应的 q 处增加切线。分段线性情形则更新折点。
- [probe_order_exact.py:277](../standalone/topo/runs/probe_order_exact.py#L277) `if not added:`: 当前订单的各证据项均达到细化容差时停止加点。该条件检查的是当前订单。全菜单最优精度仍要看最终上界和重算收益的差。
- [probe_order_exact.py:286](../standalone/topo/runs/probe_order_exact.py#L286) `J = order_value(case, u)-c if sel.any() else 0.`: 用原始 κ 重算所选订单的净收益。负收益时退回零订单。
- [probe_order_exact.py:289](../standalone/topo/runs/probe_order_exact.py#L289) `return J, u, c, max(float(m.ObjBound), J), status`: 返回净收益、订单、费用、求解上界和状态。比较最终可行收益与上界才能判断这一小时还有多少改进空间。

## standalone/topo/method/probe.py


本模块提供小时预测、订单引起的电压及评分变化、两棵树的预测分离度，以及电压带内的离散报价。文件开头介绍了较早的 v16 方案。当前一天的决策顺序由 probe_cert.probe_day 实现。


### ProbeSettings ([probe.py:38](../standalone/topo/method/probe.py#L38))



- [probe.py:40](../standalone/topo/method/probe.py#L40) `psi: float = 5.              # CNY per half-BIC unit; PLACEHOLDER until the knee of the cost-coverage curve`: 配置类本身默认 ψ=5。独立入口 alg2.configure 将 ψ 设为 20,000/m 元/单位证据，覆盖较早的 N4 参数。
- [probe.py:42](../standalone/topo/method/probe.py#L42) `price_up: float = 1.2        # CNY per kWh of extra consumption`: 增加用电量时，每 kWh 支付 1.2 元。
- [probe.py:43](../standalone/topo/method/probe.py#L43) `price_down: float = 4.       # CNY per kWh of reduced consumption`: 减少用电量时，每 kWh 支付 4 元。
- [probe.py:46](../standalone/topo/method/probe.py#L46) `band: tuple = (.96, 1.035)   # pu, for the leader and every rival`: 电压预测的允许区间为 [0.96,1.035] pu，逐一检查当前比较的各棵树。
- [probe.py:47](../standalone/topo/method/probe.py#L47) `z: float = 2.33`: 在电压带两端各预留 2.33 个估计标准差。
- [probe.py:48](../standalone/topo/method/probe.py#L48) `transformer: float = 1.      # rating, in base powers`: 变压器有功上限为 1 pu，检查总表预测功率加订单净调节量。
- [probe.py:51](../standalone/topo/method/probe.py#L51) `sizes: int = 4`: 每户每个可行方向提供四档调节量。

### 模块级代码 ([probe.py:1](../standalone/topo/method/probe.py#L1))



- [probe.py:55](../standalone/topo/method/probe.py#L55) `RB_MAX = .1     # pu (0.08 ohm at 0.4 kV, 200 kVA): the largest r + x tan(phi) an order's predicted effect may use. A`: RB_MAX 当前为 0.1 标幺。在 0.4 kV、200 kVA 基准下对应 0.08 Ω，用于限制订单预测中每条线的等效阻抗。

### kappa ([probe.py:67](../standalone/topo/method/probe.py#L67))



- [probe.py:72](../standalone/topo/method/probe.py#L72) `a = (q/2-delta)/s`: 计算均值 q/2 与剩余缺口 δ 之差对应的标准化距离。
- [probe.py:74](../standalone/topo/method/probe.py#L74) `return q/2-(q/2-delta)*cdf-s*pdf`: 根据正态假设计算截断到 δ 的期望证据。

### forecast ([probe.py:77](../standalone/topo/method/probe.py#L77))



- [probe.py:79](../standalone/topo/method/probe.py#L79) `rows = slice(hour % 24, None, 24)`: 在已有观测中每隔 24 小时取一行，得到此前各天相同时刻的记录。
- [probe.py:80](../standalone/topo/method/probe.py#L80) `return dict(p=fp[rows].mean(0)-fp.mean(0), q=fq[rows].mean(0)-fq.mean(0), v0sq=data["V0sq"][rows].mean(),`: 有功、无功取同一时刻的历史均值再减全时段均值。变压器侧电压平方、总表有功取同一时刻均值，平方电压差基准取已有全时段均值。

### prediction ([probe.py:84](../standalone/topo/method/probe.py#L84))


从拟合树同时预测两类量。s 和 ds 表示评分空间中的预测及其订单灵敏度，y 和 dy 用于检查各表电压。两类订单灵敏度都按每条线截断后的 r+x·tan(φ) 计算。


- [probe.py:91](../standalone/topo/method/probe.py#L91) `theta = fit.rss(fam)[1]`: 在给定树结构和阻抗边界内，用最小二乘取得各线的电阻、电抗估计。
- [probe.py:97](../standalone/topo/method/probe.py#L97) `W = Zm-model.gamma*Zm.mean(1, keepdims=True)                  # the meters' weights after S, as in Model.gram`: 对表计指示量减去按 γ 加权的表间均值，采用与评分模型相同的空间变换。
- [probe.py:99](../standalone/topo/method/probe.py#L99) `Phi = 2*np.hstack([W.T*flow_p, W.T*flow_q])                    # n x 2k: 2 P r + 2 Q x, as in Model.gram`: 按各线的有功、无功潮流生成该小时回归矩阵，供预测与不确定性传播使用。
- [probe.py:101](../standalone/topo/method/probe.py#L101) `free = np.flatnonzero((theta > 1e-9) & (theta < BOUND-1e-9))`: 计算参数协方差时，把触及上界或下界的参数视作已固定。
- [probe.py:103](../standalone/topo/method/probe.py#L103) `cov[np.ix_(free, free)] = np.linalg.pinv(fit.G[np.ix_(free, free)])   # G = F'F / sigma2`: 对自由参数对应的加权回归矩阵求伪逆，得到该部分的协方差估计。
- [probe.py:104](../standalone/topo/method/probe.py#L104) `rb = r+fc.get("tan", 0.)*x          # a block's lines: r, plus x tan(phi) when the block draws Q at tan(phi) of its P`: 订单按给定功率因数改变有功和无功。每条线路上取 r+x tan(φ)，计算单位订单引起的电压变化。
- [probe.py:105](../standalone/topo/method/probe.py#L105) `rb = np.minimum(rb, RB_MAX)         # an order's predicted response through a line at most RB_MAX (see RB_MAX)`: 将上述等效阻抗限制在 RB_MAX 以内，再计算订单增量的灵敏度。
- [probe.py:106](../standalone/topo/method/probe.py#L106) `return dict(s=Phi@theta, ds=2*(W.T*rb)@Zm, y=fc["ybar"]+2*Zm.T@(r*flow_p+x*flow_q), dy=2*(Zm.T*rb)@Zm,`: 返回评分预测、平方电压差预测、两者对调节的灵敏度，以及由参数协方差传播得到的预测协方差。

### separation ([probe.py:110](../standalone/topo/method/probe.py#L110))



- [probe.py:112](../standalone/topo/method/probe.py#L112) `Sigma = sigma2*np.eye(len(lead["s"]))+.5*lead["cov"]+.5*rival["cov"]`: 在基础噪声方差矩阵上，加上两棵树各自预测协方差的一半，构造分离度的权重。
- [probe.py:113](../standalone/topo/method/probe.py#L113) `return lead["s"]-rival["s"], lead["ds"]-rival["ds"], np.linalg.inv(Sigma)`: 返回 d、G 和逆协方差 W。订单 u 下的预测差为 d+Gu，分离度为 (d+Gu)ᵀW(d+Gu)。

### term ([probe.py:116](../standalone/topo/method/probe.py#L116))



- [probe.py:121](../standalone/topo/method/probe.py#L121) `return kappa(m-e, q)`: 默认 T0 规则按问题缺口 m−e 和分离度 q 计算有效证据。

### band_interval ([probe.py:124](../standalone/topo/method/probe.py#L124))



- [probe.py:128](../standalone/topo/method/probe.py#L128) `y_low, y_high = fc["v0sq"]-(ps.band[1]-ps.z*sv)**2, fc["v0sq"]-(ps.band[0]+ps.z*sv)**2`: 将收紧后的电压幅值带转成平方电压差的上下限。
- [probe.py:136](../standalone/topo/method/probe.py#L136) `if np.any((fixed < y_low) | (fixed > y_high)):`: 若某只表的预测值已经越界且对这户此方向的订单不敏感，则这一方向没有单户可行报价。
- [probe.py:139](../standalone/topo/method/probe.py#L139) `low, high = max(low, np.minimum(a, b).max(initial=0.)), min(high, np.maximum(a, b).min(initial=math.inf))`: 对所有候选树和所有表计的电压条件取交集，得到该户此方向可报的调节区间。

### feasible_ranges ([probe.py:143](../standalone/topo/method/probe.py#L143))



- [probe.py:148](../standalone/topo/method/probe.py#L148) `high = min(high, room, budget/(base_kw*price), ps.transformer-fc["pcc"] if sign > 0 else math.inf)`: 再以参与者可调空间、小时预算和变压器进口上限收紧报价区间。

### feasible_blocks ([probe.py:153](../standalone/topo/method/probe.py#L153))



- [probe.py:157](../standalone/topo/method/probe.py#L157) `a = low+(high-low)*k/ps.sizes`: 从区间下端向上分别取区间宽度的 1/4、1/2、3/4、全部，构成四档非零报价。
- [probe.py:159](../standalone/topo/method/probe.py#L159) `yield i, sign*a, base_kw*price*a`: 返回表号、带正负号的标幺调节量和持续一小时的人民币费用。

## standalone/topo/runs/node_probe.py


本模块确定哪些表可参与调节、各自可调多少，并检查组合订单的预测电压。模块级采购参数来自较早的 N4 试验。当前入口会重新设置采购价值和预算。


### 模块级代码 ([node_probe.py:1](../standalone/topo/runs/node_probe.py#L1))



- [node_probe.py:36](../standalone/topo/runs/node_probe.py#L36) `VALUE = 2000.                       # CNY per resolved question (earlier study's locked value)`: 2,000 元是 N4 旧设置中每个已解决问题的价值。
- [node_probe.py:37](../standalone/topo/runs/node_probe.py#L37) `PS = probe.ProbeSettings(psi=VALUE/M)`: 导入模块时按旧值构造 ψ=2,000/m。正式独立入口 alg2.configure 随后设为 20,000/m。
- [node_probe.py:38](../standalone/topo/runs/node_probe.py#L38) `SHARE, FLEX_KW = .4, 3.`: 普通住户独立地以 0.4 概率参与，抽中的住户各有 3 kW 上、下调能力。

### participants ([node_probe.py:41](../standalone/topo/runs/node_probe.py#L41))



- [node_probe.py:46](../standalone/topo/runs/node_probe.py#L46) `room = f.mg_room()/BASE_KW`: 微电网用户以电池额定有功乘以可调比例，并换算为标幺值。上下调共用这项额度，逐小时订单叠加到预生成的负荷上。订单引起的电池荷电状态变化未在各小时之间传递。
- [node_probe.py:48](../standalone/topo/runs/node_probe.py#L48) `rng = np.random.default_rng([20261128, 5, f.n, f.seed])`: 普通住户使用由算例表数和随机种子确定的随机数流。
- [node_probe.py:49](../standalone/topo/runs/node_probe.py#L49) `room = np.where(rng.random(f.n) < SHARE, FLEX_KW/BASE_KW, 0.)`: 根据抽样给每只表分配 3 kW 或零。单次算例的实际参与比例可以偏离 40%。
- [node_probe.py:51](../standalone/topo/runs/node_probe.py#L51) `room[f.singles()] = np.maximum(room[f.singles()], f.single_flex_kw/BASE_KW)`: 若对直接单户接线设置了额外灵活容量，则将这些户的可调空间至少提高到该配置值。

### band_ok ([node_probe.py:55](../standalone/topo/runs/node_probe.py#L55))



- [node_probe.py:60](../standalone/topo/runs/node_probe.py#L60) `if fc["pcc"]+u.sum() > PS.transformer:`: 先检查预测总表有功加订单净调节量是否超过变压器进口上限。
- [node_probe.py:62](../standalone/topo/runs/node_probe.py#L62) `return all(np.all((t["y"]+t["dy"]@u >= lo) & (t["y"]+t["dy"]@u <= hi)) for t in preds)`: 再检查订单作用后，各待比较树对所有表计的电压预测是否都落在收紧的带内。

## standalone/topo/method/mast.py


最大一致子树（MAST）保留物理根，寻找最多能同时保留多少个表计，使识别树与真值树在这些表计上诱导出相同结构。准确率是保留表计数除以总表计数。`cases.accuracy` 经 `mast_metrics` 调用此模块。


### clusters ([mast.py:34](../standalone/topo/method/mast.py#L34))



- [mast.py:41](../standalone/topo/method/mast.py#L41) `S = frozenset(i for i in C if 0 <= i < n)`: 将每条线路限制到编号 0 至 n − 1 的表计，排除未计量负荷叶节点。
- [mast.py:42](../standalone/topo/method/mast.py#L42) `if len(S) >= 2 and S != V:`: 只显式保存至少含两个表计且未覆盖全部表计的集合。根和各单表叶节点稍后补入。
- [mast.py:47](../standalone/topo/method/mast.py#L47) `raise ValueError("not laminar: two downstream sets cross")`: 下游集合若相交且彼此都不包含对方，就无法表示树，函数报错。

### _tree ([mast.py:51](../standalone/topo/method/mast.py#L51))



- [mast.py:54](../standalone/topo/method/mast.py#L54) `s0 = n`: 新增辅助叶节点 s0，以固定物理根的位置。
- [mast.py:55](../standalone/topo/method/mast.py#L55) `root = frozenset(range(n)) | {s0}`: 将 s0 直接放在新根之下，与原来的表计树共用该根。
- [mast.py:62](../standalone/topo/method/mast.py#L62) `parent = next(C for C in inner if u < C)`: 在严格包含当前集合的内部节点中选最小者，作为其父节点。
- [mast.py:64](../standalone/topo/method/mast.py#L64) `order = sorted(nodes, key=lambda u: (len(u), sorted(u)))`: 按叶集合大小排序，让子节点的动态规划值先于父节点求出。

### agreement ([mast.py:68](../standalone/topo/method/mast.py#L68))


采用 Steel 和 Warnow 的动态规划。F(u, v) 表示两树分别以 u 和 v 为根的子树之间，最大一致结构能够保留的总权重。


- [mast.py:75](../standalone/topo/method/mast.py#L75) `w = lambda i: n+1 if i == s0 else 1`: 每个表计权重为 1，辅助叶权重为 n + 1。即使舍弃全部 n 个表计，也不如保留辅助叶，因此最优解会保留物理根。
- [mast.py:82](../standalone/topo/method/mast.py#L82) `if not common:`: 两个子树没有共同叶标签时，共有权重为零。
- [mast.py:87](../standalone/topo/method/mast.py#L87) `F[u, v], how[u, v] = w(i), ("leaf", i)`: 两个叶节点标签相同时，记下该叶的权重与回溯标记。
- [mast.py:91](../standalone/topo/method/mast.py#L91) `if F[a, v] > best:`: 尝试从 u 下移一个子节点，再与 v 比较。
- [mast.py:94](../standalone/topo/method/mast.py#L94) `if F[u, b] > best:`: 也尝试从 v 下移一个子节点，再与 u 比较。
- [mast.py:100](../standalone/topo/method/mast.py#L100) `rows, cols = linear_sum_assignment(W, maximize=True)`: 另一种可能是两侧都在此处分叉。将两侧子节点配对，用精确最大权匹配找到可同时保留的最大总权重。
- [mast.py:121](../standalone/topo/method/mast.py#L121) `S = kept(r1, r2) - {s0}`: 从两棵树的根回溯出选中的叶节点，去掉辅助叶便得到所保留的表计。
- [mast.py:122](../standalone/topo/method/mast.py#L122) `distance = 2*n+1-F[r1, r2]`: 总权重 2n + 1 减去最优权重，即两棵树都需删去的最少表计数 D。同一个表计在两棵树中同时删除，只计一次。

### metrics ([mast.py:128](../standalone/topo/method/mast.py#L128))



- [mast.py:134](../standalone/topo/method/mast.py#L134) `mast_accuracy=1-d/n if n else 1.)`: MAST 准确率等于 1 − D/n，n 为零时约定取 1。

## standalone/topo/cases/edp.py



### 模块级代码 ([edp.py:1](../standalone/topo/cases/edp.py#L1))



- [edp.py:20](../standalone/topo/cases/edp.py#L20) `OUT = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))/"edp_profiles.npz"   # standalone/data (setup_data.py)`: 电表负荷文件名为 edp_profiles.npz，默认从独立包 data 目录读取，也可由 STANDALONE_DATA 指定数据根目录。

### load_pool ([edp.py:23](../standalone/topo/cases/edp.py#L23))



- [edp.py:26](../standalone/topo/cases/edp.py#L26) `keep = z["pool"] == name`: 按所属变压器预先划分开发池和测试池，再用 `name` 筛选所需分组。
- [edp.py:27](../standalone/topo/cases/edp.py#L27) `return z["p_kw"][keep], z["transformer"][keep]`: 返回形状为“用户数 × 481 小时”的有功序列（kW），以及各用户的变压器标识。

## standalone/topo/cases/physics.py


这里用径向配电网的交流潮流计算模拟读数的物理真值，再叠加量测误差。识别端随后使用线性近似模型拟合这些观测。


### radial_order ([physics.py:14](../standalone/topo/cases/physics.py#L14))



- [physics.py:19](../standalone/topo/cases/physics.py#L19) `if len(active) != len(buses)-1:`: 先核对投运支路数等于母线数减一，再遍历检查连通性，从而确定网络为树。
- [physics.py:27](../standalone/topo/cases/physics.py#L27) `for child, edge in sorted(adjacency[bus], key=lambda value: value[0]):`: 从根母线开始，按编号顺序广度优先遍历相邻母线。
- [physics.py:32](../standalone/topo/cases/physics.py#L32) `parent[child], incoming[child] = bus, edge`: 为每个新发现的母线记录供电父节点和接入支路。

### power_flow ([physics.py:39](../standalone/topo/cases/physics.py#L39))


在标幺制下，以恒功率负荷模型迭代求径向网络潮流。先从末端向上累加电流，再从变压器向下更新电压。


- [physics.py:49](../standalone/topo/cases/physics.py#L49) `load[:, at[label]] += p[:, k]+1j*q[:, k]`: 将每个表计的有功和无功合成复功率，累加到对应母线。
- [physics.py:51](../standalone/topo/cases/physics.py#L51) `load[:, at[extra[0]]] += extra[1]+1j*extra[2]`: 若有未计量负荷，同样将其复功率加到实际接入母线。
- [physics.py:55](../standalone/topo/cases/physics.py#L55) `current = np.conj(load/v)`: 由当前电压和指定复功率计算各负荷母线电流。
- [physics.py:57](../standalone/topo/cases/physics.py#L57) `current[:, at[parent[b]]] += current[:, at[b]]`: 由下游往上游累加各子支路电流，得到父支路总电流。
- [physics.py:60](../standalone/topo/cases/physics.py#L60) `new[:, at[b]] = new[:, at[parent[b]]]-z[b]*current[:, at[b]]`: 从父节点电压减去支路阻抗乘电流得到子节点电压，沿馈线向下更新。
- [physics.py:65](../standalone/topo/cases/physics.py#L65) `return order, np.abs(v), v[:, 0]*np.conj(current[:, 0]), np.abs(current)`: 返回母线顺序、各母线电压幅值、PCC 复功率以及电流幅值。

### Meters ([physics.py:69](../standalone/topo/cases/physics.py#L69))


表计对同一算例保持固定的增益误差。实际模拟从此处获取增益，再由 `node_study.Meters` 按绝对小时抽取噪声，所以长短算例在共同小时可逐一比较。此类的 `read` 保留的是算例库原始接口。


### Meters.__init__ ([physics.py:74](../standalone/topo/cases/physics.py#L74))



- [physics.py:75](../standalone/topo/cases/physics.py#L75) `rng = np.random.default_rng(np.random.SeedSequence([20261125, 14, *seed_key]))`: 用算例种子初始化随机流，生成本次算例固定的误差参数。
- [physics.py:77](../standalone/topo/cases/physics.py#L77) `self.v_gain, self.v0_gain = v_gain*rng.normal(size=n), v_gain*rng.normal()`: 普通表计和 PCC 的电压增益误差默认按标准差 0.05% 抽取。
- [physics.py:78](../standalone/topo/cases/physics.py#L78) `self.p_gain, self.q_gain = pq_gain*rng.normal(size=n), pq_gain*rng.normal(size=n)`: 普通表计有功和无功的增益误差独立抽取，默认标准差为 0.3%。

### Meters.read ([physics.py:82](../standalone/topo/cases/physics.py#L82))



- [physics.py:84](../standalone/topo/cases/physics.py#L84) `return dict(P=p*(1+self.p_gain+noise(p, self.pq_noise)), Q=q*(1+self.q_gain+noise(q, self.pq_noise)),`: 有功和无功读数等于真值乘以「1 + 增益误差 + 随机噪声」，随机噪声默认标准差为 0.5%。
- [physics.py:85](../standalone/topo/cases/physics.py#L85) `V=v*(1+self.v_gain+noise(v, self.v_noise)), V0=v0*(1+self.v0_gain+noise(v0, self.v_noise)),`: 表计电压和 PCC 电压同样计入增益和随机噪声，电压噪声默认标准差为 0.05%。
- [physics.py:86](../standalone/topo/cases/physics.py#L86) `Ppcc=s_pcc.real*(1+self.pcc_gain[0]+noise(v0, self.pq_noise)),`: 用 PCC 复功率的实、虚部分别生成有功与无功读数，并应用 PCC 自身的增益误差。

### hourly ([physics.py:90](../standalone/topo/cases/physics.py#L90))



- [physics.py:92](../standalone/topo/cases/physics.py#L92) `return a.reshape(len(a)//4, 4, *a.shape[1:]).mean(axis=1)`: 将相邻的四个 15 分钟时段取平均，得到每个小时的值。

## standalone/alg1.py


对照伪代码读这个入口最直接。输入逐小时量测，先估计未计量功率，再建模、构造候选树和筛选线路。首轮求解后反复生成、选择、交换线路，最后修整树，检查线路和负荷位置。研究脚本中对应的配置名是 X240。


### 模块级代码 ([alg1.py:1](../standalone/alg1.py#L1))



- [alg1.py:31](../standalone/alg1.py#L31) `PROPOSED = dict(first_votes=3, first_seconds=900., rounds=8, until_stable=True, select_loop=True, labels=False,`: X240 初始池要求至少三票，首次树 MIQP 限时 900 秒，启用轮内重选，最多执行八轮并在树稳定时停止。
- [alg1.py:32](../standalone/alg1.py#L32) `evidence=False, node_gamma=.5, node_swap=True, node_warm=True, node_seconds=240., short_seconds=60,`: 宽节点的附加罚分系数取 0.5，从已有候选解开始优化。节点求解限时 240 秒，轮内选树限时 60 秒。

### settings ([alg1.py:36](../standalone/alg1.py#L36))



- [alg1.py:38](../standalone/alg1.py#L38) `return replace(Settings(), **PROPOSED)`: 将本方法采用的参数覆盖到 Settings 的默认配置上。

### algorithm1 ([alg1.py:41](../standalone/alg1.py#L41))



- [alg1.py:56](../standalone/alg1.py#L56) `u = balance(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"])`: 第 1 步，用公共连接点（PCC）的功率减去各表功率及估计损耗，得到未计量净功率的有功和无功序列。
- [alg1.py:58](../standalone/alg1.py#L58) `load = abs(share) >= st.gate`: 对有功均值的占比取绝对值。达到 1% 时增加叶节点 n，负值也可触发，例如未计量发电。
- [alg1.py:63](../standalone/alg1.py#L63) `model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)`: 第 2 步，为这组数据建立统一评分模型，每条共享线路按电阻、电抗两个参数计价。
- [alg1.py:67](../standalone/alg1.py#L67) `trees = builder_trees(P, Q, Y, V0sq, u)`: 第 3 步，用九种构树结果提出候选分组。
- [alg1.py:68](../standalone/alg1.py#L68) `votes = Counter(C for t in trees for C in set(canonical(t)))`: 每棵树对同一分组最多投一票。
- [alg1.py:72](../standalone/alg1.py#L72) `pool = canonical(C for C in canonical(C for t in trees for C in t) if votes[C] >= st.first_votes)`: 第 4 步，取至少三棵树共同提出的线路作为首轮候选池。
- [alg1.py:75](../standalone/alg1.py#L75) `pool, starts = with_load(pool, n), [frozenset(place_load(model, t)[0]) for t in trees]`: 有未计量负荷时，为同一分组生成含负荷和不含负荷的版本，并分别为初始树选择负荷位置。
- [alg1.py:78](../standalone/alg1.py#L78) `T, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)`: 第 5、6 步，比较多个起点的局部搜索结果，将较好的可行树送入候选池上的混合整数二次规划（MIQP）。
- [alg1.py:81](../standalone/alg1.py#L81) `for k in range(st.rounds):                        # Alg. 1, line 7: at most R = 8 passes`: 第 7 步，进入最多八轮的结构搜索。
- [alg1.py:87](../standalone/alg1.py#L87) `T, pinfo = price(model, T, start_lines, [], seconds, st)`: 第 9–11 步，在节点上提议新线，再用轮初线路和新增线路重新选树。
- [alg1.py:89](../standalone/alg1.py#L89) `T, sinfo = swaps(model, T, [], st)`: 第 12 步，尝试用同一节点处的其他子分支组合替换当前线路。
- [alg1.py:95](../standalone/alg1.py#L95) `if set(canonical(T)) == Tk:                   # Alg. 1, line 13: a pass that changes nothing ends the loop`: 第 13 步，本轮结束时若线路集合与轮初相同，记录稳定并停止。
- [alg1.py:101](../standalone/alg1.py#L101) `T = [tuple(C) for C in finish(model, [tuple(C) for C in canonical(T)], st.node_seconds)[0]]`: 第 14 步，检查根部的替换，再移动单个叶节点改善评分。根部节点优化采用 240 秒上限。
- [alg1.py:102](../standalone/alg1.py#L102) `T = [tuple(C) for C in prune(model, T)[0]]`: 第 15 步，逐条检查删线后增加的评分能否抵得上节点的附加罚分，先删余量最小的线路。
- [alg1.py:103](../standalone/alg1.py#L103) `T = [tuple(C) for C in decided(model, T)[0]]`: 第 16 步，去掉删除代价低于判定阈值的线路。
- [alg1.py:106](../standalone/alg1.py#L106) `certified = {str(list(L)): certify(model, T, L, n, certificate_seconds) for L in cabinet_lines(T)}`: 第 17 步，对选中的柜线候选分别执行节点翻转与跨线移表检查。节点翻转的默认时限为 60 秒。
- [alg1.py:110](../standalone/alg1.py#L110) `place = None if not load else dict(share=share, **load_place(model, T),`: 第 18 步，记录未计量负荷占比、沿途线路、次优移动的评分差及存在性证据。判定其位置的阈值约为 8.51。
- [alg1.py:112](../standalone/alg1.py#L112) `return dict(tree=[list(C) for C in meter_lines(T, n)[0]], lines=[list(C) for C in canonical(T)],`: 第 19 步，返回 tree（投影到电表的分组）和 lines（含可能的未计量叶节点），并附证书、过程和耗时。

## standalone/alg2.py


算法 2 的入口先配置当日预算和识别参数，再由 probe_cert 逐小时选择并执行探测动作。


### 模块级代码 ([alg2.py:1](../standalone/alg2.py#L1))



- [alg2.py:34](../standalone/alg2.py#L34) `BUDGET = (12, 2000., 30000., 20000.)   # homes per order, CNY per hour, CNY per day, CNY per decided question (psi =`: 独立版的四个值依次为最多 12 户、每小时 2000 元、每日 30000 元，以及一个达标问题估值 20000 元。

### configure ([alg2.py:38](../standalone/alg2.py#L38))



- [alg2.py:46](../standalone/alg2.py#L46) `probe_order_exact.HOMES = int(homes)`: 限制一次指令最多纳入 12 户。
- [alg2.py:47](../standalone/alg2.py#L47) `node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))`: 分别设置每小时和每天的支出上限。
- [alg2.py:48](../standalone/alg2.py#L48) `node_probe.PS = probe.ProbeSettings(psi=float(value)/node_probe.M)`: 把收益按每单位评分差换算，系数为 20,000/m。
- [alg2.py:49](../standalone/alg2.py#L49) `node_probe2.KEEP_MARGIN = node_probe2.PREV_POLISH = node_probe2.M`: 日末比较新旧树以及修整旧树时，均使用门槛 m。
- [alg2.py:50](../standalone/alg2.py#L50) `node_probe2.ST = settings()                 # Algorithm 1 at the ladder's start and each day's end (refit)`: 每组对照的起点和每个探测日末使用 X240 识别配置。

### day ([alg2.py:56](../standalone/alg2.py#L56))



- [alg2.py:60](../standalone/alg2.py#L60) `return probe_cert.probing_day(f, sim, data, tree, first_hour, 1)`: 从指定树和首小时开始，返回更新后的量测、日末树和该日记录。

### ladder ([alg2.py:63](../standalone/alg2.py#L63))



- [alg2.py:70](../standalone/alg2.py#L70) `return dict(probe_cert.split_rung(f, k), settings=info)`: 在长为 D 天的算例中先被动观察 D−k 天，再探测 k 天。命令行默认 D=6、k=1。

## standalone/cases.py


算例构造与评分入口。单次运行和批处理共享这里的指标定义。


### 模块级代码 ([cases.py:1](../standalone/cases.py#L1))



- [cases.py:24](../standalone/cases.py#L24) `DEV_SEEDS, CONFIRM_SEEDS = (81, 82, 83), (91, 92)`: 81、82、83 标记为开发种子，91、92 标记为确认种子。case 的数据池另由 pool 参数指定，默认 dev。

### case ([cases.py:27](../standalone/cases.py#L27))



- [cases.py:33](../standalone/cases.py#L33) `f = mc.make_main(layout, seed, draw, pool)`: 用布局、种子、抽样编号与数据池生成算例。
- [cases.py:35](../standalone/cases.py#L35) `f = replace(f, hidden=tuple(hidden))`: 通过放置位置、功率占比和类型指定一处未计量净负荷。
- [cases.py:36](../standalone/cases.py#L36) `return f if 24*days == f.hours else replace(f, hours=24*days)`: 从同一算例开始处截取指定天数。5+1 取前六天。

### case_set ([cases.py:39](../standalone/cases.py#L39))



- [cases.py:40](../standalone/cases.py#L40) `return [(layout, seed, draw) for seed in seeds for layout in layouts for draw in draws]`: 依次列举种子、布局和抽样编号的所有组合。

### readings ([cases.py:43](../standalone/cases.py#L43))



- [cases.py:45](../standalone/cases.py#L45) `return Simulator(f).hours(0, 24*days)`: 从小时 0 开始生成指定天数的量测，默认八天。

### meters_only ([cases.py:48](../standalone/cases.py#L48))



- [cases.py:50](../standalone/cases.py#L50) `return [tuple(C) for C in canonical(g for g in (tuple(i for i in C if i < n) for C in lines) if len(g) >= 2)]`: 去掉编号 n 的负荷叶，仅保留至少含两只实测表的组，再排序去重。

### accuracy ([cases.py:53](../standalone/cases.py#L53))



- [cases.py:64](../standalone/cases.py#L64) `m = mc.mast_metrics([C for C in T if len(C) < f.n], f)`: 在电表分组上计算最大一致子树，返回能保留的电表数。
- [cases.py:67](../standalone/cases.py#L67) `right=round(mc.right_paths(T, f)[0]/f.n, 4),`: 对每块表比较其到变压器沿途的全部分组，计算完全一致的比例。
- [cases.py:68](../standalone/cases.py#L68) `behind=None if not behind else round(mc.right_paths(T, f, behind)[0]/len(behind), 4),`: 将相同的路径判断限定在真实柜线下游电表，分母为这些电表的数量。
- [cases.py:69](../standalone/cases.py#L69) `cabinets=len(cabs), found=sum(L in set(T) for L in cabs), certified=sum(L in cert for L in cabs),`: 分别统计真实柜线总数、恢复数，以及恢复且通过证书检查的条数。
- [cases.py:70](../standalone/cases.py#L70) `extra=len(set(T)-true), crossing=sum(any(cross(C, R) for R in true) for C in T),`: extra 计入所有多余分组。crossing 进一步要求它和某个真实分组有交集且互不包含。
- [cases.py:71](../standalone/cases.py#L71) `certified_wrong=sum(1 for L in cert if L not in true))`: 在调用方传入的证书集合中统计错误分组。主动运行摘要事先只传入真实柜线，该字段在此路径恒为零。

### load_accuracy ([cases.py:74](../standalone/cases.py#L74))



- [cases.py:81](../standalone/cases.py#L81) `return dict(true_path=[list(C) for C in true], path=[list(C) for C in found], path_right=found == true,`: 比较未计量负荷的完整分组路径，另报位置判定与评分余量。

### pooled ([cases.py:85](../standalone/cases.py#L85))



- [cases.py:90](../standalone/cases.py#L90) `return dict(cases=len(rows), mast=round(sum(r["mast_kept"] for r in rows)/max(n, 1), 4),`: 汇总时把保留电表数相加，再除以总电表数。
- [cases.py:91](../standalone/cases.py#L91) `right=round(sum(r["right"]*r["n"] for r in rows)/max(n, 1), 4),`: 路径正确率按表数加权，柜后正确率按柜后表数加权。F1 按算例取平均。

### model_for ([cases.py:98](../standalone/cases.py#L98))



- [cases.py:99](../standalone/cases.py#L99) `return model_of(readings(f, days))[0]`: 默认用前八天量测建立诊断用模型，也接受显式指定的天数。

## standalone/run_case.py


单算例命令。默认只做八天被动识别。加 --probe 时按相同日历比较 x+k 和 (x+k)+0，默认 5+1 对 6+0，结果写入 JSON。


### run ([run_case.py:22](../standalone/run_case.py#L22))



- [run_case.py:30](../standalone/run_case.py#L30) `days = passive+k if probe else 8`: 选择同一对照所用的日历长度，默认探测对照共六天。
- [run_case.py:35](../standalone/run_case.py#L35) `out = alg1.algorithm1(cases.readings(f, days))              # the case's days`: 被动组在全部这些天的常规量测上运行算法 1。
- [run_case.py:36](../standalone/run_case.py#L36) `cert = [json.loads(L) for L, c in out["certified"].items() if c["decided"]]`: 从算法 1 的证书字典中读取通过检查的候选线路。
- [run_case.py:37](../standalone/run_case.py#L37) `row["alg1"] = dict(out, accuracy=cases.accuracy(f, out["tree"], cert),`: 将结构、证书和未计量负荷的位置分别与仿真真值比较。
- [run_case.py:40](../standalone/run_case.py#L40) `row["ladder"] = ladder_record(f, alg2.ladder(f, k), k)`: 运行主动组，压缩保存探测前和最后一个探测日后的结果。

### ladder_record ([run_case.py:45](../standalone/run_case.py#L45))



- [run_case.py:52](../standalone/run_case.py#L52) `cert = [L for L, c in zip(f.root_lines(), x["certified"]) if c]`: 这里将通过的真实柜线传入 accuracy。主动组的其他错误证书计数要另读同层的 wrong，并核对它的大小筛选条件。
- [run_case.py:55](../standalone/run_case.py#L55) `day = rung["days"][-1]`: 只取最后一个探测日。多日费用和逐小时指令须读取 alg2.ladder 返回的各天明细。
- [run_case.py:57](../standalone/run_case.py#L57) `end=side(day, cost=day["cost"], hours=day["hours"], kept=day["kept"]),`: cost 和 hours 分别是最后一天的支出和实际下单小时数，kept 记录日末是否保留原树候选。

### show ([run_case.py:61](../standalone/run_case.py#L61))



- [run_case.py:65](../standalone/run_case.py#L65) `print(f"{row['case']} {row.get('days', 8)}+0: MAST accuracy {pct(a['mast'])}, right path {pct(a['right'])}, behind cabinets "`: 对使用全部被动观测的算法 1，打印 MAST 准确率、路径正确率、柜线找回与确认数等指标。
- [run_case.py:77](../standalone/run_case.py#L77) `d = e["mast_kept"]-row["alg1"]["accuracy"]["mast_kept"]`: 同一算例比较两组最大一致子树保留的电表数，输出主动组改善、持平或变差。

### main ([run_case.py:86](../standalone/run_case.py#L86))



- [run_case.py:100](../standalone/run_case.py#L100) `row = run(a.layout, a.seed, a.draw, a.probe, a.k, not (a.probe and a.only_ladder), hidden, a.passive)`: 探测时由 --passive 和 --k 决定天数组合。--only-ladder 可跳过等天数的全被动对照。

## standalone/run_all.py


批量运行所选布局、种子和抽样编号，按住宅组 A 和微电网组 M 汇总。主动模式逐算例比较保留电表数。


### job ([run_all.py:24](../standalone/run_all.py#L24))



- [run_all.py:28](../standalone/run_all.py#L28) `return run_case.run(layout, seed, draw, probe, passive=passive)`: 一个任务处理一个布局、种子与抽样编号的组合。
- [run_all.py:31](../standalone/run_all.py#L31) `return dict(case=f"{layout}_{draw}_s{seed}", error=repr(e), traceback=traceback.format_exc())`: 捕获算例内的异常，将错误和调用栈作为一行写入文件。

### table ([run_all.py:34](../standalone/run_all.py#L34))



- [run_all.py:41](../standalone/run_all.py#L41) `for rung, acc in ((f"{x+k}+0", [r["alg1"]["accuracy"] for r in sel if "alg1" in r]),`: 分别汇总同天数的全被动结果、主动组起点和主动组终点。
- [run_all.py:49](../standalone/run_all.py#L49) `d = [r["ladder"]["end"]["accuracy"]["mast_kept"]-r["alg1"]["accuracy"]["mast_kept"]`: 只对同时含主动和被动结果的算例作配对比较。

### main ([run_all.py:59](../standalone/run_all.py#L59))



- [run_all.py:85](../standalone/run_all.py#L85) `todo = [t for t in todo if t[:3] not in done]`: 恢复运行仅用布局、种子和抽样编号匹配成功行。更换配置或源码版本时选新输出文件。
- [run_all.py:88](../standalone/run_all.py#L88) `for j in as_completed([pool.submit(job, t) for t in todo]):`: 进程池按完成先后逐行写入结果。
- [run_all.py:101](../standalone/run_all.py#L101) `print(table([r for r in rows if "error" not in r]))`: 汇总整个输出文件里的成功行。核对失败行和实际分母，复用旧文件也会带入其他布局的结果。

## standalone/alg2_smoke.py


第七项一致性检查使用的短算例。在 12 块表上比较两天被动加一天探测的两套实现。


### 模块级代码 ([alg2_smoke.py:1](../standalone/alg2_smoke.py#L1))



- [alg2_smoke.py:11](../standalone/alg2_smoke.py#L11) `FEEDER = dict(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3)`: 六个分组各有两块表，仿真总长三天。
- [alg2_smoke.py:36](../standalone/alg2_smoke.py#L36) `f = LoadFeeder(**FEEDER, hidden=LOAD) if "--load" in sys.argv else Feeder(**FEEDER)`: 用 --load 切换到含一个未计量负荷的配对算例。

### fingerprint ([alg2_smoke.py:15](../standalone/alg2_smoke.py#L15))



- [alg2_smoke.py:17](../standalone/alg2_smoke.py#L17) `rung = probe_cert.split_rung(f, 1)`: 使用当前载入的软件包运行 2+1，对应独立版或研究版。
- [alg2_smoke.py:19](../standalone/alg2_smoke.py#L19) `out = dict(start=sorted(map(list, rung["start"]["tree"])), end=sorted(map(list, day["tree"])),`: 提取起止树、支出、逐小时指令、树的保留标记及相关设置，供两套实现比对。

## ptid/runs/main_cases.py（节选函数）


研究版的批处理入口。run 用于识别及其对照，full 把识别和探测拆开并行。实验使用 ptid，独立版的 topo 由它固定配置并裁剪生成。这里列出相关函数。


### 模块级代码 ([main_cases.py:1](../ptid/runs/main_cases.py#L1))



- [main_cases.py:889](../ptid/runs/main_cases.py#L889) `BASELINES = ("B", "L", "SB")         # baselines: never the proposed arm that a probing ladder runs inside its days`: B、L、SB 属于基线。自动选择探测日内使用的识别配置时会将它们排除。
- [main_cases.py:890](../ptid/runs/main_cases.py#L890) `ABLATION_BASE = "X240"               # E2's ablations take one part off this arm (EXPERIMENTS.md). "S" until`: E2 的消融以 X240 为基准，每次改变对应步骤。
- [main_cases.py:1085](../ptid/runs/main_cases.py#L1085) `PRUNE = True        # development (seed 81): the proposed arm ends with prune(); rows record what it removed`: 启用规定的末端剪枝步骤。
- [main_cases.py:1086](../ptid/runs/main_cases.py#L1086) `DECIDED = True      # Algorithm 1's last step for basic and proposed and inside probing (2026-11-30, night; decided by me`: 启用按证据阈值去除线路的步骤。
- [main_cases.py:614](../ptid/runs/main_cases.py#L614) `HIDDEN_LAYOUTS = ("A1", "A2p")`: 未计量负荷实验默认从 A1 和 A2p 两种布局构成配对情况。
- [main_cases.py:615](../ptid/runs/main_cases.py#L615) `HIDDEN_PLACES = ("cabinet", "end", "board")`: 改变负荷接入位置，包括柜端、馈线末端和配电板。
- [main_cases.py:616](../ptid/runs/main_cases.py#L616) `HIDDEN_SHARES = (.05, .10)`: 负荷占已计量平均功率的 5% 或 10%。
- [main_cases.py:1519](../ptid/runs/main_cases.py#L1519) `PROBE_LIMITS = "mid"   # Algorithm 1 inside probing (start of the ladder, end of each day): the proposed arm's settings`: 研究版以 mid 时限档构造探测日内的识别设置，再采用指定配置覆盖相应字段。例如 X240 将节点求解时限改为 240 秒。

### limits ([main_cases.py:879](../ptid/runs/main_cases.py#L879))



- [main_cases.py:885](../ptid/runs/main_cases.py#L885) `"mid": replace(SHORT, short_seconds=60, long_seconds=60, flip_seconds=30, node_seconds=60,`: mid 的基础设置给树与节点求解各 60 秒、翻转检查 30 秒，具体实验配置可以覆盖这些值。

### arm_settings ([main_cases.py:894](../ptid/runs/main_cases.py#L894))


把每组对照转换为识别器读取的一套 Settings。


- [main_cases.py:899](../ptid/runs/main_cases.py#L899) `B = replace(st, wide_node_miqp=False, node_swap=True)`: B 是早期基线，关闭宽节点 MIQP。
- [main_cases.py:900](../ptid/runs/main_cases.py#L900) `D = replace(st, node_gamma=.5, node_swap=True, node_warm=True)`: D 启用节点优化和热启动，宽节点罚分系数为 0.5。
- [main_cases.py:911](../ptid/runs/main_cases.py#L911) `"S": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,`: S 使用三票候选池、900 秒首轮求解，以及每轮重新选择线路的稳定性循环。
- [main_cases.py:921](../ptid/runs/main_cases.py#L921) `"SB": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,`: SB 共享起始设置，在宽节点处跳过 MIQP，用于 E1 的基线对照。
- [main_cases.py:929](../ptid/runs/main_cases.py#L929) `arms["X240"] = replace(arms["S"], node_seconds=240.)`: X240 在 S 上将单次节点求解时限设为 240 秒。
- [main_cases.py:933](../ptid/runs/main_cases.py#L933) `arms.update({"XG": replace(X, wide_node_greedy=True, node_pairs=False),   # a greedy union search at wide nodes`: XG 将宽节点求解改为贪心搜索并关闭成对增线，用于研究版的 E2 消融。
- [main_cases.py:935](../ptid/runs/main_cases.py#L935) `"X1": replace(X, first_votes=1), "X4": replace(X, first_votes=4),     # the vote pool: 1 or 4 votes`: X1 将首轮入池票数降为一票，X4 提高到四票。
- [main_cases.py:937](../ptid/runs/main_cases.py#L937) `"XN": replace(X, select=False),               # no selection after line generation`: XN 取消生成新线后的重新选树。
- [main_cases.py:938](../ptid/runs/main_cases.py#L938) `"XW": replace(X, node_swap=False),            # no swaps`: XW 取消节点线路交换。
- [main_cases.py:939](../ptid/runs/main_cases.py#L939) `"XE": replace(X, end_steps=False),            # no end steps (root swap, polish, prune)`: XE 跳过末端的根部交换、移表修整和剪枝。
- [main_cases.py:940](../ptid/runs/main_cases.py#L940) `"XD": replace(X, decided_step=False),         # no decided step`: XD 跳过按判定阈值删线的步骤。
- [main_cases.py:941](../ptid/runs/main_cases.py#L941) `"X0": replace(X, node_gamma=0.),              # no wide-node price`: X0 将宽节点搜索的附加罚分系数设为零。
- [main_cases.py:947](../ptid/runs/main_cases.py#L947) `"XC": replace(X, node_seconds=3600., cert_seconds=3600.),`: XC 把节点求解和证书检查的上限都放宽到 3,600 秒。

### own_first ([main_cases.py:954](../ptid/runs/main_cases.py#L954))



- [main_cases.py:956](../ptid/runs/main_cases.py#L956) `return bool(st.first_extra or st.first_votes > 1 or st.first_seconds)`: 含独立首轮池设置或首轮时限的配置分别求第一棵树。

### one ([main_cases.py:959](../ptid/runs/main_cases.py#L959))


对同一个算例按指定配置运行算法 1，记录构树基线、真柜线证据、各组估计树、证书和耗时。


- [main_cases.py:970](../ptid/runs/main_cases.py#L970) `data = Simulator(f).history()`: 从该算例读取全部被动历史，默认八天。E6 通过 --days 改变长度。
- [main_cases.py:973](../ptid/runs/main_cases.py#L973) `model, load = model_of(data)`: 建立模型，用功率平衡残差决定是否附加未计量叶节点。
- [main_cases.py:974](../ptid/runs/main_cases.py#L974) `trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)`: 单独计算九种构树方法的结果，供基线比较。
- [main_cases.py:980](../ptid/runs/main_cases.py#L980) `roots=[dict(line=list(rl), share=len(rl)/f.n, evidence=score(model, [C for C in true if C != rl])-h_true,`: 从真树中删去一条真实柜线，记录评分上升量，作为事后诊断。
- [main_cases.py:992](../ptid/runs/main_cases.py#L992) `row["source"] = dict(true_path=[list(g) for g in src], true_place=str(src[0]) if src else "None")`: 为含未计量负荷的仿真保存其真实位置与路径，用于评分。
- [main_cases.py:995](../ptid/runs/main_cases.py#L995) `for name, st in arm_settings(limits(limit)).items():`: 遍历可用的识别配置。
- [main_cases.py:996](../ptid/runs/main_cases.py#L996) `if name not in arms:`: 仅执行此次命令指定的配置。
- [main_cases.py:1000](../ptid/runs/main_cases.py#L1000) `search.THREADS = st.node_threads`: 设置每次节点求解使用的线程数。不同线程和墙钟时限可能改变搜索深度。
- [main_cases.py:1003](../ptid/runs/main_cases.py#L1003) `out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], *((None, None) if blind else`: 调用研究版 identify，完成门限判断、构树、筛池、首轮优化和后续迭代。
- [main_cases.py:1012](../ptid/runs/main_cases.py#L1012) `revised = st.select_loop               # the revised Algorithm 1 (S and its variants): its end steps`: 通过 select_loop 区分采用修订流程的配置。
- [main_cases.py:1013](../ptid/runs/main_cases.py#L1013) `ends = revised and st.end_steps        # (ALGORITHM1_REVISED.md 4.1), as probing's refit runs them: root swap,`: 只有修订版识别流程且 end_steps 开启时，才执行该分支的后处理。XE 跳过此分支。
- [main_cases.py:1017](../ptid/runs/main_cases.py#L1017) `lines = [tuple(C) for C in finish(m, lines, st.node_seconds)[0]]    # the root swap's node MIQP limit`: 在根节点检查替换，然后做逐叶修整。X240 给该节点求解 240 秒。
- [main_cases.py:1020](../ptid/runs/main_cases.py#L1020) `lines = [tuple(C) for C in polish(m, canonical(lines), m.n)[0]]`: SB 只做逐叶修整。
- [main_cases.py:1023](../ptid/runs/main_cases.py#L1023) `lines, pruned = prune(m, lines)`: 按 prune 的规则删线并保存记录。
- [main_cases.py:1027](../ptid/runs/main_cases.py#L1027) `lines, undecided = decided(m, lines)`: 保存按证据阈值剔除的线路。XD 跳过此步。
- [main_cases.py:1029](../ptid/runs/main_cases.py#L1029) `tree = canonical(g for g in (grouping(C, f.n) for C in lines) if g) if with_source else lines`: 从含未计量叶节点的线路中投影出电表分组。
- [main_cases.py:1038](../ptid/runs/main_cases.py#L1038) `found = [rl in set(tree) for rl in roots]`: 逐条核对真实柜线是否出现在估计树中。
- [main_cases.py:1049](../ptid/runs/main_cases.py#L1049) `arm["passes"] = [dict(added=[list(C) for C in x["price"].get("added", [])],`: 保存各轮新增线路，供 E2 检查消融影响。
- [main_cases.py:1057](../ptid/runs/main_cases.py#L1057) `cs = st.cert_seconds or label_seconds    # the node flip test's limit (Settings.cert_seconds)`: 确定证书翻转检查的时限，常规 X240 在此为 60 秒，XC 为 3,600 秒。
- [main_cases.py:1058](../ptid/runs/main_cases.py#L1058) `cert = [certify(m, lines, support[rl], f.n, cs) if ok else None`: 对已经找到的真实柜线运行局部证书检查。
- [main_cases.py:1064](../ptid/runs/main_cases.py#L1064) `arm["extra_decided"] = sum(certify(m, lines, support[C], f.n, cs)["decided"] for C in big)`: extra_decided 记录通过证书检查的大型错误线路数，范围受 big 的筛选条件限制。
- [main_cases.py:1067](../ptid/runs/main_cases.py#L1067) `src = source_report(m, lines, tree, out, revised)`: 汇总未计量负荷的估计位置和证据。
- [main_cases.py:1071](../ptid/runs/main_cases.py#L1071) `arm["source"].update(path_right=sorted(map(tuple, src["path"])) ==`: 用真实路径校验估计结果。
- [main_cases.py:1076](../ptid/runs/main_cases.py#L1076) `arm["node_solves"] = [list(x) for x in search.SOLVES]   # (children, seconds, status, gap) of each node MIQP`: 保存各节点 MIQP 的子分支数、求解时间、状态和相对间隙，可用来核对 E3 中哪些子问题闭合了间隙。

### main_instances ([main_cases.py:603](../ptid/runs/main_cases.py#L603))



- [main_cases.py:607](../ptid/runs/main_cases.py#L607) `yield make_main(layout, seed, i, pool)`: 为每个布局、种子及抽样编号构造算例。

### hidden_instances ([main_cases.py:621](../ptid/runs/main_cases.py#L621))



- [main_cases.py:633](../ptid/runs/main_cases.py#L633) `yield f`: 可先生成无隐藏负荷的对照。
- [main_cases.py:637](../ptid/runs/main_cases.py#L637) `yield replace(f, hidden=(place, share, what))`: 添加不同位置、份额和净负荷类型的配对算例，类型 pv 表示发电。

### proposed_arm ([main_cases.py:1187](../ptid/runs/main_cases.py#L1187))



- [main_cases.py:1191](../ptid/runs/main_cases.py#L1191) `p = [a for a in arms if a not in BASELINES]`: 确定哪个非基线配置负责探测起点及日内重新识别。

### with_settings ([main_cases.py:1207](../ptid/runs/main_cases.py#L1207))


E6 在同一布局上改变天数、电压噪声或柜线阻抗。


- [main_cases.py:1217](../ptid/runs/main_cases.py#L1217) `g = replace(f, **{k: v for k, v in (("hours", 24*args.days), ("v_noise", args.v_noise)) if v},`: 仅将显式启用的时长和电压噪声设置写回算例。
- [main_cases.py:1218](../ptid/runs/main_cases.py#L1218) `roots=tuple((c, r*args.cable_scale, p) for c, r, p in f.roots))`: 按比例调整柜线电阻参数。
- [main_cases.py:1220](../ptid/runs/main_cases.py#L1220) `raise SystemExit(f"--days {args.days}: {f.name} starts at hour {f.start} and the profiles end at hour "`: 检查选定起点和天数是否落在 EDP 曲线可用的 481 小时内。

### run ([main_cases.py:1226](../ptid/runs/main_cases.py#L1226))


run 子命令负责 E1、E2、E3、E5 的识别部分以及 E6。


- [main_cases.py:1228](../ptid/runs/main_cases.py#L1228) `done = {r["feeder"]["name"] for r in read_rows(out)}`: 用已写入文件的馈线名识别已处理算例。
- [main_cases.py:1230](../ptid/runs/main_cases.py#L1230) `cases = hidden_instances(args.seeds, args.layouts or HIDDEN_LAYOUTS, args.per_seed, args.pool,`: --hidden 分支改为生成未计量负荷配对算例。
- [main_cases.py:1233](../ptid/runs/main_cases.py#L1233) `cases = instances(args.seeds, args.widths or WIDTHS, args.r_levels or (MAIN_R if args.layouts else R_LEVELS),`: 常规分支按布局、种子、宽度与线路参数生成算例。欲复现 EDP 主算例须显式选择相应负荷与布局。
- [main_cases.py:1236](../ptid/runs/main_cases.py#L1236) `cases = with_settings(cases, args)`: 把这次实验的天数、噪声及电缆参数应用到所有算例。
- [main_cases.py:1241](../ptid/runs/main_cases.py#L1241) `jobs = {pool.submit(one, f, args.limits, 60., arms_of(f)): f for f in todo}`: 将尚未运行的算例提交进程池。
- [main_cases.py:1246](../ptid/runs/main_cases.py#L1246) `write_row(out, row)`: 每个已完成的评估占 JSONL 文件一行。

### probe_one ([main_cases.py:1497](../ptid/runs/main_cases.py#L1497))



- [main_cases.py:1503](../ptid/runs/main_cases.py#L1503) `probe_settings(budget, switches, arm)`: 每个进程先设置自己的预算与方法开关。
- [main_cases.py:1504](../ptid/runs/main_cases.py#L1504) `return stamp((node_probe2.one if "v1" in switches else probe_cert.one)(f, D_tree, splits), budget, switches, arm)`: 在当前进程的设置下运行整组探测，v1 开关选择旧流程。将预算、开关和算法配置写入返回记录。

### stamp ([main_cases.py:1507](../ptid/runs/main_cases.py#L1507))



- [main_cases.py:1513](../ptid/runs/main_cases.py#L1513) `row["refit_arm"] = arm`: 在结果行明确保存探测期间重新识别用的是哪个配置。

### probe_settings ([main_cases.py:1525](../ptid/runs/main_cases.py#L1525))


设置研究版的探测预算、证据门槛、权重和内部识别参数。独立版由 alg2.configure 完成对应设置。


- [main_cases.py:1536](../ptid/runs/main_cases.py#L1536) `probe_order_exact.HOMES = int(homes)    # the certificate-driven day's orders (before 2026-12-01 this stayed at the`: 设置每小时最多可选的用户数。
- [main_cases.py:1538](../ptid/runs/main_cases.py#L1538) `node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))`: 设置每小时和每日的支出上限。
- [main_cases.py:1539](../ptid/runs/main_cases.py#L1539) `node_probe.PS = P.ProbeSettings(psi=float(value)/node_probe.M)`: 把每个判定问题的价值换成采购目标中的系数。
- [main_cases.py:1548](../ptid/runs/main_cases.py#L1548) `node_probe2.ST = arm_settings(limits(PROBE_LIMITS))[arm]`: 使用选定的内部识别配置。
- [main_cases.py:1552](../ptid/runs/main_cases.py#L1552) `node_probe2.KEEP_MARGIN = node_probe2.M`: 日末替换当前树需要达到规定的评分改善。
- [main_cases.py:1553](../ptid/runs/main_cases.py#L1553) `node_probe2.PREV_POLISH = node_probe2.M         # the day's end moves a meter only on decided evidence`: 日末修整原树候选时，移动一块表也需达到门槛 m。
- [main_cases.py:1554](../ptid/runs/main_cases.py#L1554) `probe_cert.WEIGHTS = ("stakes" if "stakes_weights" in switches else "context" if "context_weights" in switches`: 根据开关设定探测问题的权重方式，登记的正式设置采用 accuracy。

### full_one ([main_cases.py:1564](../ptid/runs/main_cases.py#L1564))



- [main_cases.py:1567](../ptid/runs/main_cases.py#L1567) `row = one(f, limit, arms=arms)`: 先生成识别结果行。
- [main_cases.py:1569](../ptid/runs/main_cases.py#L1569) `return row, probe_one(f, row["arms"][a]["tree"], splits, budget, switches, a)`: 旧版 v1 分支基于识别结果继续运行整组探测。

### part ([main_cases.py:1572](../ptid/runs/main_cases.py#L1572))


执行 E4 单个算例中可以独立调度的一部分。


- [main_cases.py:1579](../ptid/runs/main_cases.py#L1579) `row = one(f, limit, arms=arms) if what == "base" else None`: base 任务运行指定的识别配置。
- [main_cases.py:1582](../ptid/runs/main_cases.py#L1582) `return row, probe_cert.head(f, row["arms"][a]["tree"] if row else D_tree)`: 已有识别结果可直接生成 head，保留对照用的树及附加诊断。
- [main_cases.py:1583](../ptid/runs/main_cases.py#L1583) `return None, probe_cert.passive_rung(f) if what == "passive" else probe_cert.split_rung(f, k)`: passive 任务单独跑全被动重识别。split 任务执行给定的 k 个探测日。

### part_cost ([main_cases.py:1586](../ptid/runs/main_cases.py#L1586))



- [main_cases.py:1588](../ptid/runs/main_cases.py#L1588) `return f.n*{"split": 1+1.25*(k or 0), "base": .3+len(arms), "head": .3, "passive": 1.}[what]`: 用规模和任务类型估计工作量，将耗时可能较长的部分优先调度。

### full ([main_cases.py:1591](../ptid/runs/main_cases.py#L1591))


full 子命令将识别、全被动对照和各探测组合拼成完整的研究记录。


- [main_cases.py:1598](../ptid/runs/main_cases.py#L1598) `base = {r["feeder"]["name"]: r for r in read_rows(out)}`: 读取可复用的既有识别行。
- [main_cases.py:1627](../ptid/runs/main_cases.py#L1627) `parts = [(f, w, k) for f in todo for w, k in [("head" if f.name in base else "base", None),`: 有识别结果时只生成 head，无结果时运行 base。
- [main_cases.py:1629](../ptid/runs/main_cases.py#L1629) `*(("split", k) for k in args.splits)]]`: 为各个 k 独立创建探测任务。总长八天时，k=1 对应 7+1。
- [main_cases.py:1631](../ptid/runs/main_cases.py#L1631) `jobs = {pool.submit(part, f, w, args.budget, sw, base[f.name]["arms"][a]["tree"] if w == "head" else None,`: 将已拆分的任务提交进程池。
- [main_cases.py:1648](../ptid/runs/main_cases.py#L1648) `pr = stamp(probe_cert.assemble(g["head", None], g.get(("passive", None)),`: 同一算例所需的部分到齐后，组装结果并写入实验设置。

### main ([main_cases.py:1656](../ptid/runs/main_cases.py#L1656))



- [main_cases.py:1669](../ptid/runs/main_cases.py#L1669) `p.add_argument("--budget", type=lambda s: tuple(float(x) for x in s.split(",")), default=(12, 150, 2000, 2000),`: 研究版命令行的默认预算是 12、150、2000、2000。复现实验的 12、2000、30000、20000 需要显式传入。
- [main_cases.py:1686](../ptid/runs/main_cases.py#L1686) `p.add_argument("--arms", type=lambda s: tuple(s.split(",")), default=("B", "D"),`: --arms 选择识别基线、X240、消融或延长时限的配置。
- [main_cases.py:1690](../ptid/runs/main_cases.py#L1690) `p.add_argument("--splits", type=lambda s: tuple(int(x) for x in s.split(",")), default=(1, 2, 3))`: --splits 列出各组采用的探测天数。
- [main_cases.py:1696](../ptid/runs/main_cases.py#L1696) `p.add_argument("--days", type=int, default=0, help="run, full (E6, the trap test): days of data per evaluation (0: the case's 8)")`: --days 指定每次评估的观测天数。默认 0 表示沿用算例时长，常规主算例为八天。
- [main_cases.py:1697](../ptid/runs/main_cases.py#L1697) `p.add_argument("--v-noise", type=float, default=0.,`: --v-noise 改变量测电压的噪声水平。
- [main_cases.py:1699](../ptid/runs/main_cases.py#L1699) `p.add_argument("--cable-scale", type=float, default=1.,`: --cable-scale 缩放柜线电阻参数。

## ptid/runs/probe_cert.py（节选函数）


研究版保留可切换的探测设计。这里解读组合不同实验结果的外层函数。独立版日内流程见 topo/runs/probe_cert.py。


### head ([probe_cert.py:895](../ptid/runs/probe_cert.py#L895))


head 保存评估用的 proposed 和附加修整后的 proposed_finished。当前逐例主动／被动对比读取前者。


- [probe_cert.py:905](../ptid/runs/probe_cert.py#L905) `D_tree = node_probe2.decided(model, D_tree)[0]`: 按判定规则处理输入树。
- [probe_cert.py:906](../ptid/runs/probe_cert.py#L906) `ref, moves = node_probe2.finish(model, D_tree, node_probe2.ST.node_seconds)`: 额外做一次根部替换和逐叶修整，根部时限跟随内部识别配置。
- [probe_cert.py:908](../ptid/runs/probe_cert.py#L908) `ref = node_probe2.decided(model, ref)[0]`: 对修整后的树再执行判定步骤。
- [probe_cert.py:910](../ptid/runs/probe_cert.py#L910) `proposed_finished=dict(**outcome(model, ref, f, seconds), moves=moves), splits={},`: 将附加结果放在 proposed_finished 中，供诊断及识别旧报告的口径。

### passive_rung ([probe_cert.py:914](../ptid/runs/probe_cert.py#L914))



- [probe_cert.py:918](../ptid/runs/probe_cert.py#L918) `passive, model, passive_moves, _ = node_probe2.refit(data, seconds)   # its model (the gate as Algorithm 1 decided)`: 单独在所有被动观测上运行探测流程内部的算法 1，作为同一识别实现的全被动对照。

### assemble ([probe_cert.py:985](../ptid/runs/probe_cert.py#L985))



- [probe_cert.py:987](../ptid/runs/probe_cert.py#L987) `row = dict(top, splits={str(k): s for k, s in splits.items()})`: 将识别起点、可选的全被动重拟合和各组主动结果拼成一行。

### one ([probe_cert.py:994](../ptid/runs/probe_cert.py#L994))



- [probe_cert.py:997](../ptid/runs/probe_cert.py#L997) `return assemble(head(f, D_tree, seconds), passive_rung(f, seconds), {k: split_rung(f, k, seconds) for k in splits})`: 汇总基础识别结果、全被动重识别对照和指定的各组探测结果。

## experiments/node_miqp/diagnostics/day_replay.py


从结果行保存的同一棵起始树重放首个探测日。E4b 据此比较改变一个部件后所下的指令和日末拓扑。


### 模块级代码 ([day_replay.py:1](../experiments/node_miqp/diagnostics/day_replay.py#L1))



- [day_replay.py:48](../experiments/node_miqp/diagnostics/day_replay.py#L48) `settings = [x.split("=") for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else []`: 解析 NAME=VALUE 开关，例如 PHI=0。
- [day_replay.py:52](../experiments/node_miqp/diagnostics/day_replay.py#L52) `crossing = [r["feeder"] for r in rows if not laminar(r["splits"][str(k)]["start"]["tree"])]`: 检查旧起始树，存在交叉分组时放弃该重放。
- [day_replay.py:59](../experiments/node_miqp/diagnostics/day_replay.py#L59) `for job_ in as_completed([pool.submit(job, r, k, settings) for r in rows]):`: 一个进程任务负责一条记录的探测日。

### job ([day_replay.py:21](../experiments/node_miqp/diagnostics/day_replay.py#L21))



- [day_replay.py:24](../experiments/node_miqp/diagnostics/day_replay.py#L24) `setattr(mod, name, type(getattr(mod, name))(float(value)))`: 按原变量类型更新指定模块中的开关。
- [day_replay.py:26](../experiments/node_miqp/diagnostics/day_replay.py#L26) `mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), row.get("switches") or (),`: 恢复该行运行时的预算和开关。
- [day_replay.py:27](../experiments/node_miqp/diagnostics/day_replay.py#L27) `row.get("refit_arm", "D"))     # Algorithm 1 inside the day as the row ran it (E4: X240; until`: 同时恢复该行的重拟合配置，历史缺字段时使用源码指定的默认值。
- [day_replay.py:35](../experiments/node_miqp/diagnostics/day_replay.py#L35) `_, _, day = P.probing_day(f, sim, sim.hours(0, start), row["splits"][str(k)]["start"]["tree"], start, 1)`: 用原起点和相同日历执行主动探测日。
- [day_replay.py:36](../experiments/node_miqp/diagnostics/day_replay.py#L36) `split = dict(row["splits"][str(k)], days=[day], seconds=time.perf_counter()-t0, switches=P.run_switches(),`: 在新行保存这次重放实际使用的开关和耗时。

## experiments/node_miqp/diagnostics/ladder_accuracy.py


对照评估脚本，用真树计算各组的 MAST 和路径指标，逐算例比较主动组与同天数的全被动组。


### 模块级代码 ([ladder_accuracy.py:1](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L1))



- [ladder_accuracy.py:24](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L24) `RUNGS = (("8+0", "8+0 (Algorithm 1's tree, as E1)"), ("8+0 refit", "8+0 (the ladder's Algorithm 1, fair)"),`: 定义统计表的组合。8+0 第一行采用 E1 的算法 1 输出。另有 8 天重识别、7 天被动及 7+1、6 天被动及 6+1、6+2。

### path ([ladder_accuracy.py:29](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L29))



- [ladder_accuracy.py:30](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L30) `return frozenset(tuple(sorted(C)) for C in tree if i in C)`: 用全部包含电表 i 的分组表示它到变压器的路径。

### feeder_of ([ladder_accuracy.py:33](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L33))



- [ladder_accuracy.py:35](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L35) `return mc.make_main(layout, int(seed[1:]), int(draw), pool)`: 从结果行标识恢复布局、种子、抽样和数据池。

### score ([ladder_accuracy.py:38](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L38))



- [ladder_accuracy.py:44](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L44) `return dict(mast=f.n-mast.agreement([C for C in on_meters if 2 <= len(C) < f.n], T, f.n)[0],`: 将估计树投影回电表，计算最大一致子树保留的表数。
- [ladder_accuracy.py:45](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L45) `f1=d["f1"], right=sum(path(tree, i) == path(T, i) for i in range(f.n)), n=f.n,`: 分别保存线路 F1、整条路径正确的表数和总表数。
- [ladder_accuracy.py:47](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L47) `verified=sum(path(tree, i) == path(T, i) for i in certified),`: 在通过证书的真实柜线下游统计整条路径正确的表数。

### main ([ladder_accuracy.py:53](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L53))



- [ladder_accuracy.py:65](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L65) `rungs["8+0"] = r["proposed"]`: 当前全被动对照取 proposed，即识别阶段给出的树。
- [ladder_accuracy.py:73](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L73) `rungs[k] = S["days"][-1]`: 探测组终点取该组最后一个探测日的树。
- [ladder_accuracy.py:83](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L83) `bad = [name for name, d in rungs.items() if not laminar(d["tree"])]`: 树中若有交叉分组就舍弃该评估。
- [ladder_accuracy.py:92](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L92) `pairs.setdefault(key, []).append((label, sc["8+0"]["mast"], sc["1"]["mast"]))`: 将同一算例的被动和主动 MAST 保留数配成一对。
- [ladder_accuracy.py:112](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L112) `p = sum(comb(w+l, k) for k in range(w, w+l+1))/2**(w+l) if w+l else 1.`: 忽略平局，在有胜负的配对上算单侧符号检验的尾概率。

## experiments/node_miqp/diagnostics/arm_compare.py


E1、E2 使用这个脚本在同一批算例上并排比较实验配置。


### 模块级代码 ([arm_compare.py:1](../experiments/node_miqp/diagnostics/arm_compare.py#L1))



- [arm_compare.py:25](../experiments/node_miqp/diagnostics/arm_compare.py#L25) `arms_of[name].update({a+suffix: x for a, x in r["arms"].items()})`: 按算例名合并不同文件中保存的实验配置。
- [arm_compare.py:29](../experiments/node_miqp/diagnostics/arm_compare.py#L29) `for a in [a for a, x in A.items() if not laminar(x["tree"])]:`: 排查并排除存在交叉分组的估计树。
- [arm_compare.py:82](../experiments/node_miqp/diagnostics/arm_compare.py#L82) `print(f"| {a} | {100*t['kept']/t['n']:.1f}% | {100*t['right']/t['n']:.1f}% | {100*t['rb']/max(t['nb'], 1):.1f}% | {t['found']:.0f} / {cert} of "`: 生成按组汇总的表格，先报告保留表计的 MAST 比例，再报告路径和柜线等指标。
- [arm_compare.py:99](../experiments/node_miqp/diagnostics/arm_compare.py#L99) `added = {C for p in x["passes"] for C in canonical([tuple(C) for C in p.get("added", [])])}`: 从迭代记录汇总新增线路。
- [arm_compare.py:100](../experiments/node_miqp/diagnostics/arm_compare.py#L100) `dropped = set(canonical([tuple(u["line"]) for u in x.get("undecided", [])]))`: 收集判定阶段被删的线路，同真树比较哪些删对、哪些删错。
- [arm_compare.py:129](../experiments/node_miqp/diagnostics/arm_compare.py#L129) `cmp[k][0 if ma[k] > mb[k] else 1 if ma[k] < mb[k] else 2] += 1`: 对每项指标按算例分别计胜、负、平。

### measures ([arm_compare.py:35](../experiments/node_miqp/diagnostics/arm_compare.py#L35))



- [arm_compare.py:39](../experiments/node_miqp/diagnostics/arm_compare.py#L39) `mast = mc.mast_metrics(x["tree"], f)["mast_distance"]`: MAST 距离等于需删除的最少表数，保留数为总表数减去该距离。
- [arm_compare.py:41](../experiments/node_miqp/diagnostics/arm_compare.py#L41) `return dict(right=right, n=n, rb=rb, nb=nb, kept=n-mast, mast=mast, found=sum(x["found"]), cabs=len(x["found"]),`: 保存某个算例、某个算法配置的计数，包括正确路径数、可比较表计数、MAST 保留表数及柜线找回数。

## experiments/node_miqp/diagnostics/procedure_check.py


逐小时核对预算、候选树、判定和采购权重，可读取已有结果，也可使用脚本自带的小算例。


### 模块级代码 ([procedure_check.py:1](../experiments/node_miqp/diagnostics/procedure_check.py#L1))



- [procedure_check.py:33](../experiments/node_miqp/diagnostics/procedure_check.py#L33) `DEFAULT = dict(phi=True, kappa_half=True, weights="accuracy", pi="decided", kappa="usefulness", a_r="one", steady=True,`: 记录过程审查所期望的默认开关，用于与各条实验记录实际保存的值逐项核对。

### check ([procedure_check.py:39](../experiments/node_miqp/diagnostics/procedure_check.py#L39))



- [procedure_check.py:42](../experiments/node_miqp/diagnostics/procedure_check.py#L42) `fails[rule].append(what)`: 按规则收集失败原因，最后集中报告。

### check_rung ([procedure_check.py:45](../experiments/node_miqp/diagnostics/procedure_check.py#L45))



- [procedure_check.py:52](../experiments/node_miqp/diagnostics/procedure_check.py#L52) `check("switches", sw.get(k) == v, f"{label}: {k}={sw.get(k)}")`: 对比记录中的设置和预期值。
- [procedure_check.py:55](../experiments/node_miqp/diagnostics/procedure_check.py#L55) `check("trees", laminar(T), f"{label} {name}")`: 检查树中的任意两组是否互不相交或一方包含另一方。
- [procedure_check.py:64](../experiments/node_miqp/diagnostics/procedure_check.py#L64) `check("orders", len(u) <= probe_order_exact.HOMES, f"{label} hour {h}: {len(u)} homes")`: 检查每小时下单用户数。
- [procedure_check.py:65](../experiments/node_miqp/diagnostics/procedure_check.py#L65) `check("orders", e["cost"] <= cap_hour+0.5, f"{label} hour {h}: {e['cost']} CNY")`: 检查每小时支出是否超过金额上限及舍入容差。
- [procedure_check.py:67](../experiments/node_miqp/diagnostics/procedure_check.py#L67) `check("orders", sum(abs(a) for a in u.values()) <= cap+5e-4, f"{label} hour {h}: power cap")`: 将各用户动作的绝对值相加，与总功率上限比较。
- [procedure_check.py:71](../experiments/node_miqp/diagnostics/procedure_check.py#L71) `check("questions", g < need+0.006 and need >= M-0.006, f"{label} hour {h} {k}: gap {g} need {need}")`: 根据记录的评分差和门槛，检查被标为待判定的问题。
- [procedure_check.py:77](../experiments/node_miqp/diagnostics/procedure_check.py#L77) `w, lw = 2*p*max(0., phi-pi)/n*M/max(delta, .1), e["weight"][k]`: 从已保存的分项重新计算采购权重，与日志相对照。
- [procedure_check.py:93](../experiments/node_miqp/diagnostics/procedure_check.py#L93) `acc[name] = 100*(n-mast.agreement(on, T, n)[0])/n if laminar(on) else float("nan")`: 检查起点和终点的分组后，分别计算 MAST 保留率。

### main ([procedure_check.py:100](../experiments/node_miqp/diagnostics/procedure_check.py#L100))



- [procedure_check.py:101](../experiments/node_miqp/diagnostics/procedure_check.py#L101) `mc.probe_settings((12, 2000, 30000, 20000), (), "X240")`: 加载该实验的预算和 X240 配置。
- [procedure_check.py:102](../experiments/node_miqp/diagnostics/procedure_check.py#L102) `check("feedback", P.kappa_of(1., 2., .5) == P.kappa_of(-1., 2., .5), "kappa_of not direction-free at p0 = 1/2")`: 检查先验取 1/2 时，累计证据方向相反、幅度相同是否给出同一校准系数。
- [procedure_check.py:116](../experiments/node_miqp/diagnostics/procedure_check.py#L116) `check_rung(f, S, label, replay_old="replay" in r and "start_switches" not in S)`: --rows 读取已有逐小时记录并按其版本检查。
- [procedure_check.py:121](../experiments/node_miqp/diagnostics/procedure_check.py#L121) `rung = P.split_rung(f, 1)`: 直接运行时构造一个探测日，小型检查算例采用 2+1。

## experiments/node_miqp/diagnostics/attention_check.py（节选函数）


对照逐小时日志，检查探测支出投向哪些问题、移除了哪个模块，以及最后恢复了哪些真实线路。真值仅用于事后评分。


### kind_of ([attention_check.py:50](../experiments/node_miqp/diagnostics/attention_check.py#L50))



- [attention_check.py:62](../experiments/node_miqp/diagnostics/attention_check.py#L62) `return "cabinet line" if c < len(lines) and lines[c] in cabinets else "lateral line"`: 按被编辑的线路把问题标为柜线或支线。

### attention ([attention_check.py:89](../experiments/node_miqp/diagnostics/attention_check.py#L89))



- [attention_check.py:102](../experiments/node_miqp/diagnostics/attention_check.py#L102) `short[kind(k)] += max(e["need"][k]-g, 0.)    # delta_R: its weight in eq. 15`: 按问题类型累计未解决的小时数和距目标门槛的评分差。
- [attention_check.py:106](../experiments/node_miqp/diagnostics/attention_check.py#L106) `evid[kind(k)] += x`: 按类型累计订单预计带来的证据量。

### day_aims ([attention_check.py:121](../experiments/node_miqp/diagnostics/attention_check.py#L121))


将一个探测日的各项诊断计数加总。


- [attention_check.py:136](../experiments/node_miqp/diagnostics/attention_check.py#L136) `build.append(0 if i == 0 else build[-1]+bool(e.get("asked")))`: 以首小时和每次重建候选集为界，区分不同搜索阶段。
- [attention_check.py:172](../experiments/node_miqp/diagnostics/attention_check.py#L172) `added[k] = max(0., min(expect[k], need)-min(passive[k], need))`: 先把主动和被动预期证据分别截到问题所需的余量，再计算非负增量。
- [attention_check.py:176](../experiments/node_miqp/diagnostics/attention_check.py#L176) `share = e["cost"]*a/total if total > 0 else 0.`: 按各问题的预期增量比例分摊该小时费用。
- [attention_check.py:179](../experiments/node_miqp/diagnostics/attention_check.py#L179) `x["cny_not_arriving"] += share   # orders on R after its realised share fell below half`: 累计实现证据低于预期一半后仍用于该问题的支出。
- [attention_check.py:194](../experiments/node_miqp/diagnostics/attention_check.py#L194) `x["cal_ke"] += e["kappa"][k]*pred`: 比较实际评分差变化与原始预测、校准后预测。
- [attention_check.py:202](../experiments/node_miqp/diagnostics/attention_check.py#L202) `x["brier_pi"] += (pi-y)**2`: 用 Brier 分数衡量被动达标概率预测的平方误差。
- [attention_check.py:209](../experiments/node_miqp/diagnostics/attention_check.py#L209) `decided = Q["led"] or k == end_lead or end.get(k, 2*M) >= M`: 综合是否曾领先、日末是否领先和日末分差，对问题作事后分类。
- [attention_check.py:220](../experiments/node_miqp/diagnostics/attention_check.py#L220) `x["useless"] += 1`: 将仍未解决且主动相对被动的预计达标概率增幅不足 0.1 的问题计入该诊断。
- [attention_check.py:229](../experiments/node_miqp/diagnostics/attention_check.py#L229) `x["settled_right"] += (tw[0] > 0 and Q["led"]) or (tw[0] < 0 and decided and not Q["led"])`: 用真树判断问题最终的取舍方向是否正确。
- [attention_check.py:157](../experiments/node_miqp/diagnostics/attention_check.py#L157) `x["false_leader_hours"] += 1`: 若当小时领先树比该轮起始树偏离真树更远，累计这样的小时数和费用。
- [attention_check.py:233](../experiments/node_miqp/diagnostics/attention_check.py#L233) `x["false_add_led" if Q["led"] else "false_add_no" if decided else "false_add_open"] += 1`: 对新增的错误线路区分曾领先、已排除和仍未解决三种结果。
- [attention_check.py:239](../experiments/node_miqp/diagnostics/attention_check.py#L239) `x["cab_found"] = len(missing & end_tree)`: 统计起始时漏掉、日末找回的真实柜线。
- [attention_check.py:247](../experiments/node_miqp/diagnostics/attention_check.py#L247) `x["laterals_true" if C in true_set else "laterals_false"] += 1`: 将新增支线按真树分为正确和多余两类。
- [attention_check.py:251](../experiments/node_miqp/diagnostics/attention_check.py#L251) `x["climb_acted"] += 1`: 记录日末局部搜索是否更换了领先树。
- [attention_check.py:257](../experiments/node_miqp/diagnostics/attention_check.py#L257) `x["mast_end"] = n-mast.agreement(on_meters(end_tree, n), true, n)[0]`: 计算日末最大一致子树的保留电表数。

### aims ([attention_check.py:317](../experiments/node_miqp/diagnostics/attention_check.py#L317))



- [attention_check.py:332](../experiments/node_miqp/diagnostics/attention_check.py#L332) `print(f"| {part} | {measure} | " + " | ".join(get(s) for s in sums) + " |")`: 按诊断项并列输出不同结果文件的数据。

### crossing ([attention_check.py:335](../experiments/node_miqp/diagnostics/attention_check.py#L335))


- [attention_check.py:340](../experiments/node_miqp/diagnostics/attention_check.py#L340) `return not laminar(S["start"]["tree"]) or not laminar(d["tree"])`: 检查起止树，对各对照统一排除含交叉分组的记录。
