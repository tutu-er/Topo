"""Source map for the 5 + 1 M2p path. No study imports or solver calls."""

from pathlib import Path


def scenario(src):
    files = dict(
        a="alg2.py",
        p="topo/runs/probe_cert.py",
        s="topo/runs/node_study.py",
        h="topo/runs/households.py",
        o="topo/runs/probe_order_exact.py",
        t="topo/method/probe.py",
        b="alg1.py",
        n="topo/runs/node_probe2.py",
    )
    lines = src

    def loc(k, n):
        return dict(filePath=files[k], line=n, expectedLineText=lines[files[k]][n - 1])

    def msg(key, frm, to, label, caller=None, line=None, target=None, why=None, reply=False):
        v = dict(type="message", key=key, style="reply" if reply else "sync", label=label, to=to, **{"from": frm})
        if not reply:
            v["kind"] = "entry" if not caller else "call" if target else "inline"
        if caller:
            v["callerKey"] = caller
        if line:
            v["callLocation"] = loc(frm, line)
        if target:
            v.update(defLocation=loc(to, target), defTitle=why)
            assert v["defLocation"]["expectedLineText"].strip().startswith("def ")
        return v

    def step(k, f, fr, n, t):
        return msg(k, f, f, t, fr, n)

    def back(fr, f, to, n, t):
        return msg(fr + "_ret", f, to, t, fr, n, reply=True)

    def group(key, kind, *pairs):
        return dict(
            type="block",
            key=key,
            blockType=kind,
            branches=[dict(condition=cond, steps=steps) for cond, steps in pairs],
        )

    start = [
        msg("day", "x", "a", "开始第 6 天的主动探测", target=168, why="编排探测、日终重选与统计"),
        step("config", "a", "day", 174, "应用当日采购参数与求解配置"),
        msg("probe", "a", "p", "带入前 120 小时量测和起始树", "day", 176, 396, "逐小时更新候选树、订单和量测"),
        step("gate", "p", "probe", 412, "初始化模型，确定当天是否纳入漏测负荷"),
        msg("world", "p", "h", "初始化微电网与电池状态", "probe", 416, 136, "按算例构造参与者模型"),
        back("world", "h", "p", 145, "得到持有电池状态的微电网对象"),
        msg("ask", "p", "p", "围绕对齐后的起始树筛选竞争树", "probe", 420, 366, "保留评分差距尚未达到目标的竞争树"),
        back("ask", "p", "p", 393, "返回含基准树 T 的候选字典"),
        step("cap", "p", "probe", 421, "按历史负荷确定总功率上限"),
    ]
    score = [
        step("loop", "p", "probe", 426, "每次只使用此前已有的量测"),
        msg("fit", "p", "s", "用截至上一小时的量测建模", "probe", 427, 261, "建立辨识模型并沿用当天的漏测负荷判定"),
        back("fit", "s", "p", 268, "返回当前模型与负荷标志"),
        msg("score", "p", "s", "对候选树逐一评分", "probe", 428, 271, "以拟合结果计算树的 H 分数"),
        back("score", "s", "p", 273, "每棵树得到一个 H，越小越好"),
        step("leader", "p", "probe", 430, "候选树中最低的 H 改善超过 4.6 才换领先树"),
        group(
            "rebuild",
            "opt",
            (
                "领先树非 T 且比 T 至少好 4.6",
                [
                    msg("again", "p", "p", "以新领先树重建问题集", "probe", 434, 366, "保留尚未排除的历史竞争树"),
                    back("again", "p", "p", 393, "返回本轮候选树字典"),
                    step("reset", "p", "probe", 437, "把新基准命名为 T 并重置证据累计值"),
                ],
            ),
        ),
        step("clear", "p", "probe", 444, "清空上小时的差距与预测记录"),
        step("feedback", "p", "probe", 445, "按已实现的证据校正预测强度"),
        msg("delta", "p", "p", "计算未解决问题的剩余差距", "probe", 447, 271, "仅保留得分差距小于目标的竞争树"),
        back("delta", "p", "p", 274, "返回未解问题及各自剩余差距"),
    ]
    order = [
        step("budget", "p", "probe", 451, "订单置空，预算取小时与全日余额的较小值"),
        msg("menu", "p", "h", "读取各电表本小时的报价", "probe", 452, 406, "按当前电量和预测净负荷生成离散报价"),
        back("menu", "h", "p", 412, "按电表返回功率与价格列表"),
        step("check", "p", "probe", 453, "检查未解问题与可用预算"),
        group(
            "eligible",
            "alt",
            (
                "仍有未解问题且预算大于 10⁻⁶ 元",
                [
                    msg(
                        "forecast",
                        "p",
                        "t",
                        "预测这一小时的潮流和首端量测",
                        "probe",
                        454,
                        77,
                        "对同一时刻的历史叶节点潮流求均值并去中心",
                    ),
                    back("forecast", "t", "p", 80, "返回潮流、首端电压平方与总有功等预测"),
                    msg(
                        "pred",
                        "p",
                        "t",
                        "逐棵预测树对采购指令的响应",
                        "probe",
                        455,
                        84,
                        "由拟合参数计算评分和电压的响应",
                    ),
                    back("pred", "t", "p", 112, "返回两组预测、灵敏度矩阵及协方差"),
                    step("predict", "p", "probe", 456, "将评分侧的预测差缩放为原来的 √κ 倍"),
                    msg("weight", "p", "p", "按评分差更新每个问题的权重", "probe", 457, 290,
                        "HG-W 将竞争树与领先树的评分差转换为采购权重"),
                    back("weight", "p", "p", 294, "返回各未解问题的权重，平分时为 1"),
                    msg(
                        "order",
                        "p",
                        "p",
                        "选择本小时的采购组合",
                        "probe",
                        458,
                        297,
                        "比较热启动方案与全菜单求解结果",
                    ),
                    msg(
                        "filter",
                        "p",
                        "o",
                        "按功率区间与预算筛选报价",
                        "order",
                        311,
                        32,
                        "筛选可行报价并为每个分组保留零选项",
                    ),
                    back("filter", "o", "p", 54, "返回两次求解共用的报价分组"),
                    msg(
                        "short",
                        "p",
                        "o",
                        "先在短名单中精确搜索",
                        "order",
                        313,
                        140,
                        "在最多六个入选电表中搜索最优组合",
                    ),
                    back("short", "o", "p", 162, "返回候选目标值、订单与成本"),
                    msg(
                        "solve",
                        "p",
                        "o",
                        "在完整可行菜单上继续求解",
                        "order",
                        315,
                        212,
                        "求解混合整数二次规划，给出订单及其界",
                    ),
                    group(
                        "exits",
                        "alt",
                        (
                            "没有可买报价",
                            [msg("no_menu", "o", "p", "空菜单，返回零向量与零上界", "solve", 232, reply=True)],
                        ),
                        (
                            "有报价但求解器未给出可行候选",
                            [
                                msg(
                                    "no_incumbent",
                                    "o",
                                    "p",
                                    "返回零向量和无穷上界，仍要比较短名单",
                                    "solve",
                                    316,
                                    reply=True,
                                )
                            ],
                        ),
                        (
                            "求解器给出可行候选",
                            [back("solve", "o", "p", 323, "返回净收益、功率向量、成本、上界及状态")],
                        ),
                    ),
                    step("positive", "p", "order", 316, "择优保留，目标相等时优先短名单"),
                    back("order", "p", "p", 319, "仅正收益且非零才返回订单，否则返回 None"),
                    step("evidence", "p", "probe", 463, "按已选向量或零向量计算预期证据"),
                    step("remember", "p", "probe", 464, "保存本小时差距与预测，供下小时反馈"),
                    step("purchase", "p", "probe", 468, "判断是否有订单需要记账"),
                    group(
                        "buy",
                        "opt",
                        (
                            "确有非空订单",
                            [
                                msg(
                                    "commit",
                                    "p",
                                    "h",
                                    "记录成交电表及承诺金额",
                                    "probe",
                                    469,
                                    436,
                                    "从已接受的报价计算承诺成本",
                                ),
                                back("commit", "h", "p", 438, "得到用于扣减预算的金额，单位为元"),
                            ],
                        ),
                    ),
                ],
            ),
            ("没有未解问题或预算不超过 10⁻⁶ 元", [step("skip", "p", "probe", 453, "跳过求解，保留空订单")]),
        ),
    ]
    delivery = [
        msg(
            "deliver",
            "p",
            "h",
            "有单或空单都执行设备控制",
            "probe",
            471,
            446,
            "用实际负荷逐刻更新电池状态并计算功率增量",
        ),
        step("zero", "h", "deliver", 454, "若为空订单，将指令转为全零向量"),
        group(
            "quarters",
            "loop",
            (
                "每小时四个 15 分钟时段",
                [
                    msg(
                        "control",
                        "h",
                        "h",
                        "同步推进有无新订单的两条轨迹",
                        "deliver",
                        462,
                        289,
                        "先保证功率和电量边界，记录购电越限",
                    ),
                    back("control", "h", "h", 310, "返回两条轨迹的净功率与更新后的电量"),
                ],
            ),
        ),
        step("soc", "h", "deliver", 468, "保存四个时段后的电量并推进时钟"),
        step("delivered", "h", "deliver", 471, "相对本小时无新单轨迹计算交付量"),
        step("increment", "h", "deliver", 472, "相对全程被动轨迹计算表计功率增量"),
        back("deliver", "h", "p", 501, "返回有功增量、零无功增量和交付日志"),
        step("spent", "p", "probe", 475, "按承诺成本累计当日支出"),
        step("logged", "p", "probe", 476, "有单和空单都写入一条小时记录"),
    ]
    meter = [
        msg(
            "hours",
            "p",
            "s",
            "把相对被动轨迹的功率增量加入负荷并计算潮流",
            "probe",
            477,
            209,
            "对四个时段的潮流结果取小时值并读表",
        ),
        msg("read", "s", "s", "叠加表计误差并计算电压平方差", "hours", 228, 181, "形成六个字段的量测字典"),
        back("read", "s", "s", 194, "形成 P、Q、Y、V0sq、Ppcc 和 Qpcc"),
        back("hours", "s", "p", 228, "返回本小时六个量测字段"),
        msg("join", "p", "s", "把本小时读数接到历史数据末尾", "probe", 477, 234, "沿时间轴逐字段拼接两个量测字典"),
        back("join", "s", "p", 235, "历史增加一行，供下一次拟合使用"),
    ]
    finish = [
        step("rescore", "p", "probe", 481, "纳入最后一行读数，重新判断领先树"),
        back("probe", "p", "a", 486, "返回扩展数据、小时日志、目标摘要和领先树"),
        msg(
            "dual", "a", "a", "用全部量测比较两个起点", "day", 179, 134, "从新拟合树和当天领先树分别出发做局部改进"
        ),
        msg(
            "first",
            "a",
            "b",
            "以全天结束时的所有数据重新建树",
            "dual",
            143,
            56,
            "构造辨识模型和候选池，给出新起点 N",
        ),
        back("first", "b", "a", 91, "返回新模型、候选池和初始树"),
        step("align", "a", "dual", 146, "将探测领先树 L 映射至新模型的叶节点"),
        msg("runN", "a", "a", "从 N 开始改进", "dual", 155, 150, "改进给定树并计算最终分数"),
        msg(
            "refine",
            "a",
            "b",
            "调用算法一的结构改进循环",
            "runN",
            152,
            94,
            "反复重选、交换与微调直到稳定或达到轮数上限",
        ),
        step("reselect", "b", "refine", 109, "生成候选线路并计入选择代价"),
        step("swap", "b", "refine", 112, "尝试交换树中的线路"),
        step("polish", "b", "refine", 115, "逐一调整叶节点位置"),
        back("refine", "b", "a", 130, "返回改进的树、每轮记录及停止原因"),
        back("runN", "a", "a", 154, "返回 N 路径的树与评分"),
        step("reuse", "a", "dual", 157, "起点相同时复用第一次改进结果"),
        step("pick", "a", "dual", 158, "仅当 L 的 H 比 N 低超过 10⁻⁹ 时选 L"),
        back("dual", "a", "a", 160, "返回选中的树、分数和两个起点的比较记录"),
        msg(
            "outcome", "a", "n", "在选定的树上评价辨识结果", "day", 182, 171, "比较真实分组并检查部分线路的认证结果"
        ),
        back("outcome", "n", "a", 192, "返回命中、认证、分组 F1 等评价指标"),
        step("summary", "a", "day", 184, "单独筛出非空订单，统计成交小时"),
        step("hourly", "a", "day", 196, "保留所有小时记录，将订单从标幺值换成 kW"),
    ]
    parts = [dict(key="x", name="第 6 天", kind="external")] + [
        dict(key=k, kind="component", name=Path(files[k]).name, location=loc(k, n))
        for k, n in zip(files, (168, 396, 198, 322, 32, 77, 56, 171))
    ]
    diag = dict(
        batchKind="diagram",
        diagramType="sequence",
        title="PROP 微电网探测日 V3 · 从量测到重选",
        participants=parts,
        steps=start + [group("hour", "loop", ("当天 h 从 0 到 23", score + order + delivery + meter))] + finish,
    )
    refs = [
        ("a", 168, "1 从前五天的辨识结果开始探测"),
        ("a", 176, "1.1 进入一天的逐时探测"),
        ("p", 396, "1.1.1 接收数据、起始树和首小时"),
        ("p", 426, "1.1.2 开始 24 小时循环"),
        ("p", 430, "1.1.3 判断是否更换领先树"),
        ("p", 447, "1.1.4 计算仍需辨别的分数差距"),
        ("p", 453, "1.1.5 检查问题与可用预算"),
        ("p", 458, "1.1.6 求解本小时采购组合"),
        ("p", 297, "1.1.6.1 组装候选树和报价"),
        ("p", 315, "1.1.6.2 用短名单结果启动全菜单求解"),
        ("p", 319, "1.1.6.3 无正收益或向量全零时返回空单"),
        ("p", 464, "1.1.7 保留反馈所需的差距与证据"),
        ("p", 471, "1.1.8 有单与空单都进入交付"),
        ("h", 446, "1.1.8.1 进入微电网控制器"),
        ("h", 454, "1.1.8.2 把空订单转换成零指令"),
        ("h", 468, "1.1.8.3 保存电量并推进一小时"),
        ("h", 471, "1.1.8.4 对比本小时不接新单的轨迹"),
        ("h", 472, "1.1.8.5 对比全程被动轨迹"),
        ("p", 477, "1.1.9 先读表再拼接量测"),
        ("p", 481, "1.1.10 最后一行入库后复核领先树"),
        ("a", 179, "1.2 日终重选并比较两个起点"),
        ("a", 134, "1.2.1 比较两个起点"),
        ("a", 143, "1.2.2 用完整数据重新建树"),
        ("a", 157, "1.2.3 相同起点复用，否则再改进一次"),
        ("a", 158, "1.2.4 从两条路径中选择最终树"),
        ("a", 184, "1.3 统计发生采购的小时数"),
        ("a", 196, "1.4 保留逐小时记录"),
    ]
    book = dict(targetGroupName="PROP 微电网探测日 V3", items=[dict(title=t, **loc(k, n)) for k, n, t in refs])

    return diag, book, [start, score, order, delivery, meter, finish]
