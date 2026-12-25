"""The path before and after probe_day. Fail the build on a stale code reference."""


def chapters(src):
    def node(file, line, snippet, name, transfer, explanation):
        text = src[file][line - 1]
        if snippet not in text or text.lstrip().startswith("#"):
            raise ValueError(f"{file}:{line} no longer contains {snippet}")
        return dict(filePath=file, line=line, expectedLineText=text, name=name, transfer=transfer, body=explanation)

    return {
        "entry": [
            node("run_case.py", 229, "row = run(", "选定算例和运行方式", "命令行参数 → 一次运行",
                 "以 M2p、种子 81、抽样 1 为例。--probe 计算同一算例的 6 天被动对照和 5 天被动加 1 天主动探测。"
                 "加上 --only-ladder 会跳过对照。单独用 --start 只生成探测前的状态。"),
            node("datafp.py", 56, "def runtime_fingerprint", "核对实际输入", "负荷文件 + 三份光伏曲线 → 数据摘要",
                 "读数模块在导入时确定路径。启动前设置 STANDALONE_DATA 可以切换目录。运行时检查两处读取路径，"
                 "对四个文件重新计算摘要。内容变化会清除曲线缓存。study 为 false 时应保留这项差异。"),
            node("cases.py", 29, "def case", "生成同一馈线的不同观测窗口", "layout · seed · draw → Case",
                 "布局确定接线方式，种子和抽样号用于生成客户与时段。M2p 有两条并列的柜线。"
                 "可选的漏测源由位置、相对平均功率和类型组成。走 5 + 1 路径时先创建 144 小时的算例。"),
            node("topo/runs/main_cases.py", 214, "is_mg =", "确定哪些电表有电池", "n 个电表 → 设备掩码与容量",
                 "M2p 对各表按 0.6 的概率抽取微电网。入选节点有光伏和 3 至 6 kW 的电池，额定储能时长 4 小时。"
                 "74 个表并不等于 74 个可调资源，菜单还取决于当时的电量和预测负荷。"),
            node("topo/runs/node_study.py", 194, "return dict(P=", "从潮流结果生成六个数组", "4 段 × 15 分钟 → 每小时 1 行",
                 "表计误差进入读数后，电表有功 P、无功 Q、电压平方差 Y 均为 T × n。Y 等于首端电压平方减各表电压平方。"
                 "首端电压平方 V0sq、公共连接点有功 Ppcc 和无功 Qpcc 都是长度 T 的向量。"),
            node("run_case.py", 113, "alg2.ladder", "分开记录比较双方", "alg1 对照组 ↔ ladder 探测组",
                 "两组共享算例和总观测时长。对照组用 144 小时被动读数，探测组后 24 小时的功率会受订单影响。"
                 "汇总要按相同布局、种子和抽样号逐例配对。"),
        ],
        "passive": [
            node("alg2.py", 217, "node_probe2.refit", "找准 5 天起点的真实入口", "120 小时 → 起始树与模型",
                 "ladder 通过 start 调用 refit，后者进入折叠代码 identify。下列步骤用 alg1.py 的显式实现解释同一方法。"
                 "纯被动对照直接运行 algorithm1，日终重选也会直接调用 first_tree 和 refine。"),
            node("topo/runs/node_probe2.py", 255, "out = identify", "将六个量测数组传给辨识器", "data 字典 → identify",
                 "默认路径不传入旧搜索记录。identify 使用相同的 WGT 配置重新搜索。返回的树由若干线路表示，"
                 "每条线路记录其下游叶节点编号。两个线路集合应当互不相交或一方包含另一方。"),
            node("alg1.py", 68, "abs(share)", "判断是否增加漏测叶节点", "公共连接点与各表的功率差 → load",
                 "公共连接点的功率扣除各表功率和估计网损。剩余有功的均值与各表总有功均值之比，绝对值达到 1% 就增加叶节点 n。"
                 "算法一返回的 lines 保留它，tree 投影到电表集合，评分前要区分两种表示。"),
            node("alg1.py", 83, "votes[C]", "从九棵树筛选初始线路", "九个构造结果 → 候选线路池",
                 "同一条线路在一棵树中只投一票，至少获得三票才进入初始池。存在漏测源时，还要扩充其放置方式。"
                 "例如下游表组 (2, 5) 和 (2, 5, 8) 可以嵌套，(2, 5) 和 (5, 8) 会交叉。"),
            node("alg1.py", 90, "solve(model, pool", "在候选池里选择初始树", "局部搜索 → 树的混合整数二次规划",
                 "先从多个起点进行局部搜索，再在候选池中求解混合整数二次规划，保留更好的结果。"
                 "即使当前模型达到求解器容差，池外仍可能有更合适的线路。"),
            node("alg1.py", 109, "price_select", "重复生成、重选、交换和微调", "当前树 → 下一轮树",
                 "每轮生成新线路，重选时计入新增代价，再做交换与单叶调整。完整一轮没有改变规范化线路集合时停止，"
                 "最多八轮。稳定表示当前搜索停止。核对结果时一起看 passes、stop 和 solver。"),
            node("topo/method/model.py", 158, "information_ratio", "分清两个时间窗口", "量测拟合 120 → 144 行 · 价格窗口 120 行",
                 "探测日每次拟合都吸收新数据。P2 线路惩罚中的信息比 η_s 始终由前 120 小时估计，"
                 "日终 DUAL 也遵守这一点。纯被动 6 + 0 对照使用全部 144 小时估计。"),
        ],
        "result": [
            node("alg2.py", 143, "alg1.first_tree", "从同一组全天读数得到两个起点", "144 行 → N₀ 和 L₀",
                 "日终用全量数据重建模型和初始树 N₀，再把探测结束时的领先树映射到新模型的叶集合得到 L₀。"
                 "若两者相同，复用一次改进的结果。字段 shared 记录起点是否相同，identical 比较最终树。"),
            node("alg2.py", 158, "path =", "选择两条改进路径中得分更低的一条", "H_N、H_L → path、tree",
                 "两条路径都按同一个模型评分。只有 H_L 比 H_N 小超过 10⁻⁹ 才选 L，其余情况保留 N。"
                 "日内领先树的切换门槛是 4.6。双起点能降低对单个起点的依赖，搜索范围仍有限。"),
            node("alg2.py", 119, "def false_certified", "区分命中、认证与误认证", "线路分组 + 仿真真值 → 评价",
                 "outcome 的 wrong 只计通过认证且覆盖过半电表的错误分组。认证要同时通过节点替换和单表跨界移动检查。"
                 "false_certified 列出通过认证的错误柜线分组，覆盖各种规模。代码把严格包含至少两条其他线路的线路当作柜线。"),
            node("alg2.py", 177, "LOG.clear", "确认求解日志的覆盖范围", "DUAL 与认证 → end.solver",
                 "进入 DUAL 前清除逐时求解日志。日终报告只覆盖随后记录的求解。status 2 表示达到求解器容差，"
                 "verified 另外要求记录的绝对间隙不超过 0.01 H。停止求解时的未知间隙单独统计。"),
            node("alg2.py", 196, "hourly=[", "找到完整的逐小时轨迹", "内存对象 → days[0].hourly",
                 "算法二返回的 hourly 有 24 条记录。每条 order 只存非零指令的表号与 kW。hours 只数非空订单小时。"
                 "成本 cost 是承诺额，settled 取决于实际交付，日内扣减预算使用前者。"),
            node("run_case.py", 115, "row[", "确认最终 JSON 保留了什么", "单例 → results/*.json",
                 "run_case 选取起点、终点、评分、认证、求解统计、费用和配置。默认文件省略 hourly。"
                 "要看完整轨迹，可在调试时查看 rung 在内存中的 days[0]。未加 --only-ladder 时还可查看 alg1 对照。"),
            node("cases.py", 87, "def pooled", "读懂批量统计的分母", "逐例结果 → 分组表",
                 "MAST 是两棵树可保留的最大一致电表集合所占比例，批量按电表数汇总。路径正确率要求整条路径相同。"
                 "柜后路径率只计真实柜后电表，分母为零时显示横线。线路 F1 在这里按算例取平均。"),
        ],
    }
