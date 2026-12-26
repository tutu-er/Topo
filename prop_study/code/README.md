# PROP 开发实验的代码索引

这里固定的是 [研究代码 fbe496d](https://github.com/tutu-er/Topo/tree/fbe496d0fef33a2b5684904307fad48b3c538ddb/topology_study)。它对应校正后的 M 类闭环和同预算实验。早期被动实验、调度脚本、后续审阅和实际馈线扩展各有来源，见下表。这个目录没有创建冻结版本。

## 打开与校验

在主仓库根目录运行下列命令。第一条只在目标不存在时创建快照，第二条只读核对。已有目录即使只有一个文件不同也会报错，不会覆盖。希望另存时，两条命令加同一个 `--output 新目录`。

```powershell
python -B prop_study/code/export_snapshot.py
python -B prop_study/code/export_snapshot.py --verify
```

导出工具只用 Python 3.10+ 标准库和本机 Git，需要本机具有源提交对象。脚本读取 Git 对象，核对文件类型、路径、Git blob 和 [逐文件清单](manifest.csv) 中的 SHA-256、字节数、提交号，按原目录和原始换行写入 [本地快照](../local/code_snapshot/)。校验会拒绝额外文件，运行实验或测试前请另复制一份工作目录。原仓库和分支状态不参与文件选择。

共 290 个文件，3,404,323 字节。研究包 65 个、测试 53 个、诊断脚本 108 个、独立版 35 个、基线及兼容模块 25 个、环境描述 4 个。诊断脚本含历史分析工具，旧脚本可能要求特定历史提交。未导出原始数据、算例、结果、日志、服务器脚本或 Git 历史。已做逐文件核对和 286 个 Python 文件的语法编译检查，本次整理未执行算例和研究测试。

## 先从哪读

阅读时先看独立版 [alg1.py](../local/code_snapshot/topology_study/standalone/alg1.py) 和 [alg2.py](../local/code_snapshot/topology_study/standalone/alg2.py)，其中把具体设置直接写进算法。独立版的 `topo/` 是同一次提交的派生副本。研究结果要沿 `ptid/` 和 `experiments/node_miqp/diagnostics/` 追溯。下表路径以 `topology_study/` 为根，`diag/` 代表后者。

| 环节 | 源文件与关键入口 | 核对要点 |
|---|---|---|
| 构建输入与选择配置 | [ptid/runs/main_cases.py](../local/code_snapshot/topology_study/ptid/runs/main_cases.py) 中的 `make_main`、`arm_settings`、`probe_settings` | 开发集 81–86 涵盖四种布局。A、M 有配对关系，换种子会改变负荷与噪声。 |
| 评分 | [ptid/method/model.py](../local/code_snapshot/topology_study/ptid/method/model.py) 中的 `line_price` | `PTID_PENALTY=p2` 选择信息量线价。5+1 用 `PTID_ETA_HOURS=120` 固定前五天估计的信息比例。研究代码导入时读取环境，线价默认 `orig`。 |
| Algorithm 1 | [ptid/method/identify.py](../local/code_snapshot/topology_study/ptid/method/identify.py) 中的 `first_tree`、`passes`、`price_select`，配合 `builders.py`、`search.py`、`miqp.py` | PROP 对应 WGT。初始候选池保留九个构造器中至少三票的线路。每轮生成、重新选择、交换、单表位置微调，树稳定或达到八轮时退出。节点罚项按候选生成时的宽度在重新选择时收取。WGT 的初始树和节点求解上限各 3,600 秒。 |
| 日内闭环 | [ptid/runs/probe_cert.py](../local/code_snapshot/topology_study/ptid/runs/probe_cert.py) 中的 `probe_day`、`order_cap`、`rebuild_day`，配合 `probe_order_exact.py` | 历史命令含 `--arm VAL0`，同时关闭起始和切换后的 Climb。日内保留切换阈值 4.6，κ 只缩放订单预期分离度。采购求解上限 20 秒。 |
| 报量、交付和对照 | [ptid/runs/households.py](../local/code_snapshot/topology_study/ptid/runs/households.py)、`probe_cert.py` 的 `baseline_seed`、`exc_order` | 校正 M 主动探测使用 battery 2 和 cap 2。核对离散报价、储能状态和实际交付费用。RAND-H、RAND-F、EXC 共用资源限制。 |
| 日末双路径 DUAL | [diag/leader_fixed.py](../local/code_snapshot/topology_study/experiments/node_miqp/diagnostics/leader_fixed.py) 中的 `job_dual` | 全天重建的新树和日内末次 leader 共用 Algorithm 1 的搜索循环，取 H 较低者，相差不超过 10⁻⁹ 时取新树。**5+1 读 DUAL 终树**，避免误用日内日志中旧流程附带的终树。 |
| 结果与核查 | [ptid/method/mast.py](../local/code_snapshot/topology_study/ptid/method/mast.py)、`ptid/runs/node_probe2.py` 的 `certify`、[diag/wrong_cert_check.py](../local/code_snapshot/topology_study/experiments/node_miqp/diagnostics/wrong_cert_check.py) | 主指标看 MAST。证书核对全量错误检查，区分识别正确、获得证书和错误证书。日内订单及参数核查见 `diag/preflight.py`、`participants_check.py`、`of_check.py`。 |

## 实验记录和运行代码分开

下表链接是记录分支 [exp/node_miqp_20261128 在 56b395f0 的记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md)。记录中的脚本路径相对 `topology_study/experiments/node_miqp/`。查某组实验时请同时核对当时的代码、输入和命令，不要用记录分支的同名模块覆盖导出文件。

| 实验 | 记录与实际入口 | 代码界线 |
|---|---|---|
| 被动辨识及消融 | [WGT 与 E2P](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L5884-L5897)，`WGT/phaseWGT96.sh`、`E2P/phaseE2P.sh` | WGT 运行版 `a6f837c`，消融版 `a1672e9`。两者均早于快照。 |
| 5+1 主结果 | [P1.2R](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L5945-L5952) 的 `P1/phaseP1R.sh` 和 [P1.2M](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6169-L6223) 的 `P1/phaseP1M.sh` | A 沿用 P1.2R。M 以校正后的 P1.2M 及其复用清单为准，包含 seed 81 先行结果，NOORD 按核验清单复用。 |
| 同预算采购 | [P1.3](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6250-L6264) 的 `P1/stage1/`、`P1/stage2/` | `fbe496d` 加已核验的先行记录。每个开发案例做 RAND-H 五次、RAND-F 两次、EXC 一次。按案例内重复汇总。 |
| 后续审阅 | [日志与拒绝检查](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6376-L6394) | `47288963` 在基准之后，未拼入本快照。 |
| 实际馈线 | [RF 分析记录](https://github.com/tutu-er/Topo/blob/56b395f0514b6bef03013f8fe9e3fa5b1587c150/topology_study/experiments/node_miqp/EXPERIMENTS.md#L6531-L6546) 的 `real_feeders/PLAN_RF.md`、`real_feeders/RESULTS_RF2.md` | 保留旧 RF 的来源。拟开展的近零负荷筛选与 M-Adaptive 应有独立输入版本，不能沿用旧 RF 指标充当新场景结果。 |

定位日末命令时可搜索下列参数组合，具体输入、进程与输出由各阶段脚本提供。

```text
leader_fixed.py --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit
```

## 另需准备

- 研究环境建议按 `environment.yml` 用 Python 3.11，核对 `requirements.txt` 以及 `topology_study/standalone/requirements.txt`。求解需要有效 Gurobi 许可，独立版指定 `gurobipy==13.0.0`。从研究版目录运行时，仓库根与 `topology_study/` 都应可被 Python 导入。
- 研究版负荷池默认位于 `outputs/topology_study/edp_profiles.npz`。重新构造请检查 `ptid/cases/edp.py` 对 `data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss/` 和 `loads/*_all.npz` 的依赖，保留原有数据划分。光伏另需 `data_external/pvgis_oviedo_2019/` 下的 `east.csv`、`south.csv`、`west.csv`。
- 复跑对照还需匹配的起始树、订单计划和逐时记录。`PTID_OUTPUTS` 只对使用 `ptid/cases/paths.py` 的路径生效，负荷池构建和光伏目录另行检查。
- 全量回归测试须在完整源码检出中运行。部分测试读取历史提交、`ptid/cases/manifest_dev.json`、`ptid/tests/golden/passive_baselines_96071c4.json` 或外部数据。精简版保留测试源代码，未收录这些依赖和旧算例构造器。快照校验只验证源码字节。
