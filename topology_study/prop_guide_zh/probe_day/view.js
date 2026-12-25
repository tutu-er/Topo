"use strict";
const $=id=>document.getElementById(id);
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const name=f=>f.split('/').pop(), pad=n=>String(n).padStart(2,'0');
const M=Object.fromEntries(D.steps.map(m=>[m.key,m]));
const P=Object.fromEntries(D.parts.map(m=>[m.key,m.name]));
const roles={x:"入口",a:"日程",p:"探测",s:"模型与表计",h:"微电网",o:"求解",t:"预测",b:"算法一",n:"评价"};
const stages=['日初','换树','采购','交付','读表','日终'];
const modes=['无未解问题','求解后空单','有成交'];
const hints=['跳过求解，仍推进电池状态并读表。','按零向量估计证据，保留求解和反馈记录。','只在这一支记录成交金额，之后与空单共用读表流程。'];
const tabs=['流程图','时序图','数据结构','书签 · '+D.marks.length];
const mobile=matchMedia('(max-width:870px)');
const exits=['solve_ret','no_menu','no_incumbent'];
let mode=0,exit=0,tab=0,key='deliver',side=0,h=0,fold=true;
const text={
 day:'从五天被动量测与起始树开始。alg2.ladder 在第 243 行调用 day。前五天占 120 行，之后每小时只追加一行。',
 config:'默认每小时最多采购 12 个电表的报价。小时和日预算分别为 2,000、30,000 元。ladder 显式应用预算。直接调用 day 且未传 budget 时，会沿用最近一次 configure 的值。',
 probe:'data 是六个数组组成的字典。probe_day 负责采集新数据，日终的树比较和认证在 day 里完成。',
 gate:'先检查起始树是否含交叉线路，再判断是否建模漏测负荷。如果起始树包含该负荷，即使未过门槛也保留对应的叶节点。',
 world:'M2p 配置使用 mg_balanced。默认 battery 模式返回 Microgrids 实例。普通住户走另一个同样有 deliver 方法的类。',
 world_ret:'世界对象保存电池的荷电状态。初始化会重放此前五天的被动轨迹，并核对模拟功率是否一致。',
 ask:'给定树在本轮字典中的键为 T。保留尚未排除的竞争树。本路径传入 climb_it=False，直接从给定树提问。',
 cap:'总功率上限取所有电表在被动期光伏、电池作用前合计平均需求的 25%。M2p 使用已有 120 小时，不看将来的负荷。',
 loop:'h 是从 0 开始的索引。日内先用历史数据建立模型，执行设备控制后才把当前小时的读数放进历史。',
 fit:'用前一小时为止的完整量测重新拟合，沿用日初确定的漏测负荷标志 load，保证候选树叶节点定义一致。拟合窗口逐时增长，P2 线路价格使用的 η_s 仍取自被动期的 120 小时。',
 score:'同一模型上逐棵计算 H。拟合误差与结构复杂度共同决定分数，越低越好。',
 leader:'H[best] 必须严格小于 H[prev] − 4.6。恰好改善 4.6 时，仍保留原领先树。下一行单独判断是否需要重建问题集。',
 again:'当前领先树不是基准 T，且比 T 至少好 4.6 时，以它为基准重新提问。此前当过基准的树也会进入筛选。',
 reset:'新问题集里 T 的含义已经改变。重置累计证据，避免将不同领先树下的差距混在一起。',
 clear:'仅当领先树不变且没有重新提问时，才把上一小时的差距变化计入累计值。换树或重建问题时清空累计值。三条路径都清空 last。只有进入本小时的求解分支，才会在第 464 行重新填入它。',
 feedback:'用累计实现与预测证据估计有效比例 κ。无历史记录时取 1，计算结果限制在 0.25 至 1。它会改变采购时看到的预测差。',
 delta:'每个剩余差距等于目标减去竞争树和领先树的评分差。仅保留正值。常规目标为 4.6，漏测负荷位置另有更高门槛。',
 budget:'先令 u = None，再取小时上限和全日余额的较小值。默认 M2p 的采购上限远小于预算。点击上方“对比三条路径”查看推算。',
 menu:'即使本小时不准备下单，也先按当前电量生成报价。M2p 给每个电表配置微电网的概率为 0.6。有可用电池的参与者按过往同刻的净负荷预测四段都能维持的调节量。报价功率用标幺值，金额用元。',
 check:'要进入采购求解，delta 必须非空且可用预算大于 10⁻⁶ 元。默认 M2p 下，跳过求解的原因是没有未解问题。',
 skip:'条件不成立时，跳过预测和求解，保留 u = None。此时 last 为空，也不写入本小时的 solver 记录。',
 forecast:'以已有数据中同一时刻的均值预测有功与无功潮流，再减去各自的全时段均值。首端电压平方与总有功使用同一时刻的均值。',
 pred:'逐棵拟合候选树。s 为加权预测，y 为电压平方差预测，ds 和 dy 是它们对各表订单功率的灵敏度。',
 predict:'只把评分侧的预测差乘以 √κ，使平方距离按 κ 缩放。电压约束沿用原始预测，第 462 行记录证据也用原始 pred。',
 weight:'HG-W 令 g 为竞争树 H 减去领先树 H，权重 w = 2 / (1 + exp(min(50, g/2)))。平分时权重为 1，差距越大权重越小。它调节各问题在采购目标里的分量，κ 则校正预测强度。',
 order:'先让运营方筛出可行报价，再做一次短名单搜索和一次全菜单求解。两个结果都参与最终比较。',
 filter:'offer_menu 是 probe_order_exact.menu 的导入别名。它按预算、功率区间等筛选报价，给每个保留的分组加入零选项。',
 short:'按最好的单个报价所带来的证据价值，最多选 6 个电表，在短名单内枚举组合。这个精确解的范围限于短名单。',
 solve:'混合整数二次规划使用筛选后的完整菜单。仅非零短名单解会写入初始解。配置为 20 秒、1% 相对间隙。最多 12 轮修正，每轮至少分配 1 秒，整段耗时可能超过 20 秒。要同时核对目标重算值、上界和状态。',
 no_menu:'可买报价为空时，提前返回状态 empty 和零向量。程序已经进入 order，后续仍会计算零指令的预期证据。',
 no_incumbent:'求解器没有可行候选时，这一层给出零向量与无穷上界。上层仍可选择短名单结果。本页的这条路径假设短名单也没有正收益订单。',
 solve_ret:'有可行候选时，返回重新评价的净收益 J、功率向量、成本、上界和状态。最终采购仍须与短名单比较。',
 positive:'当 J₀ ≥ J 时保留短名单结果。随后才判断最终的 J 是否为正、向量中是否至少有一个非零分量。',
 order_ret:'正收益且非零才会返回订单，其他情况返回 None。两者都返回 info，因此求解后空单仍有诊断信息。',
 evidence:'用原始预测计算证据。求解后没有成交时，显式传入长度为 n 的零向量，评估不采购能贡献的证据。',
 remember:'记录当下评分差和预测证据。下小时若领先树不变，可把实际评分差的变化与预测比较。',
 purchase:'只有 u 非空才执行下面的记账。第 471 行与外层采购判断同级，三条路径都会经过它。',
 commit:'把成交的非零功率和承诺金额写入 entry。金额按已接受报价计算，交付后的实际结算另行汇总。',
 deliver:'比较 453、468、471 行。第 471 行已退出两层判断，所以有单、求解后空单、跳过求解都会调用设备控制器。',
 zero:'把 None 转成长度为 n 的零指令。每个电池的状态沿用前一小时的结果，因此没有新增订单也不必然回到全程被动轨迹。',
 control:'每个时段推进两条轨迹。它们从本小时相同的电量出发，一条执行指令，另一条不接新单。优先保证电池功率与电量边界。若购电超过限额和无新单购电量二者的较大值，会记入 violations 第三项。',
 soc:'四个 15 分钟时段结束后，保存实际轨迹的电量 sa 并把时钟加 1。下一小时从这一状态出发。',
 delivered:'deliv = pa − nbs。两条轨迹从本小时相同的电量出发，差值反映新增订单本身的交付功率，单位为 kW。空单时两条轨迹一致。结算只计约定方向的交付量，最多计至订购电量。',
 increment:'dp = pa / 200 − sim.p[rows]。这里比较的是全程被动模拟。第一小时空单时没有往期订单影响。若先前订单改变了电量，当前即使 deliv 为零，dp 仍可能非零。',
 deliver_ret:'M2p 返回 4 × n 的有功标幺增量 dp、全零的无功增量 dq 和交付日志。普通住户的无功处理不同。',
 spent:'用承诺成本扣减预算。全日结算按实际交付另行计算。空订单的承诺成本保持为零。',
 logged:'无论是否采购，每小时都追加一条日志。只有进入求解的小时才有 solver 信息。',
 hours:'第 477 行先计算内层 sim.hours。用实际增量修正四个时段的负荷，计算潮流并汇总为小时量，交给表计模块。',
 read:'表计加入误差，计算 Y = 首端电压平方 − 各电表电压平方。P、Q、Y 各有 n 列，其余三个字段各有一个小时值。',
 read_ret:'read 返回六个数组。Y 存电压平方差，V0sq 存首端电压平方，Ppcc、Qpcc 是公共连接点的有功与无功。',
 join:'同一行的外层 join 取得新读数后，沿时间轴逐字段拼接。新增的这一行才会进入下一次模型拟合。',
 rescore:'最后一小时做采购决策时只有 143 行。第 144 行入库后再重建模型、计算各树 H，并按相同的领先门槛复核。',
 dual:'用完整数据重新构造 N 起点，另以日终领先树为 L 起点。在同一模型上改进、评分并选出结果。',
 first:'算法一重新判断漏测负荷，建立模型和候选线路池，再求解初始树。这里允许根据 144 行数据重新判断叶节点集合。',
 align:'把探测结束时的领先树调整到新模型的叶节点集合上，使两条路径能用相同模型比较。',
 runN:'先从 N 起点运行局部函数 run。它调用算法一的 refine，在规范化后的树上计算 H。',
 refine:'每一轮做线路生成与重选、交换、单叶调整。整轮结构不变或达到轮数上限时结束。停止原因会被记录。',
 reselect:'在当前树和新增候选线路之间重选。新增线路带有与生成位置有关的代价，只有计入代价后仍改善才接受。',
 swap:'尝试用同一位置的其他组合替换线路，并记录本轮交换次数。',
 polish:'用单叶调整进一步降低 H。若一整轮之后线路集合未变化，当前局部改进结束。',
 reuse:'比较规范化后的两个初始树。相同就复用 N 的改进结果，否则还要运行 run(L0)，复用判据不是最终树是否相同。',
 pick:'仅当 H_L < H_N − 10⁻⁹ 时选择 L，否则保留 N。日内更换领先树用 4.6，日终比较使用另一个容差。',
 outcome:'选定树之后才与真值比较。outcome 统计命中和认证，false_certified 另行检查错误柜线。真值评价不参与前面的选树。',
 summary:'hours 统计发生采购的小时数。hourly 则保留全部 24 条记录，这两个长度可以不同。',
 hourly:'day 在内存里保留逐时记录，订单从标幺值乘以 200 换成 kW。run_case 默认的 ladder.end 只取部分汇总字段。'
};
const zoom={
 day:['alg2.py',243],config:['alg2.py',63],world:['topo/runs/main_cases.py',510],
 cap:['topo/runs/probe_cert.py',261],leader:['topo/runs/node_study.py',33],
 weight:['topo/runs/probe_cert.py',283],predict:['topo/runs/probe_cert.py',355],filter:['topo/runs/probe_cert.py',90],
 solve:['topo/runs/probe_order_exact.py',285],increment:['topo/runs/node_study.py',31],
 refine:['alg1.py',126],summary:['alg2.py',190],hourly:['run_case.py',115]
};
const fields=[
 ['probe','data','时间 × 电表','P、Q、Y 为二维数组，V0sq、Ppcc、Qpcc 沿时间轴各存一个值。'],
 ['ask','trees','问题 → 树','T 标识本轮问题的基准树，lead 指向当前领先树。'],
 ['score','H','树键 → 分数','同一模型下比较，值越小越好。'],
 ['delta','delta','未解问题 → 正差值','空字典使采购求解被跳过。'],
 ['menu','offers','表号 → [(功率, 金额)]','参与者按预测提出的报价，功率用标幺值，金额用元。'],
 ['pred','pred','树键 → 预测字典','s、y 为长度 n 的向量，ds、dy、cov 为 n × n 矩阵。'],
 ['weight','weight','竞争树 → 权重','各个未解问题按当前评分差重新加权。传入求解，日志另存 p_R = w / 2。'],
 ['order_ret','u · info','n 向量或 None · 字典','功率为标幺值。只有进入求解才会产生 info。'],
 ['remember','last','竞争树 → (差距, 证据)','用于下一小时检查已实现的证据。'],
 ['delivered','deliv','4 × n · kW','相对当小时无新订单轨迹的交付功率。'],
 ['increment','dp · dq','4 × n · 标幺值','相对全程被动轨迹。微电网的 dq 全零。'],
 ['hours','sim.hours','1 个小时 · 6 个字段','四个时段经潮流计算、小时汇总和计量形成一行。'],
 ['join','join','沿第 0 维追加','行数从 120 + h 增到 121 + h。'],
 ['dual_ret','end','字典','含最终树、模型、路径与两路评分。day 会取出 model。'],
 ['hourly','hourly','24 个字典','内存中每小时一条，order 只保存非零电表和对应 kW。']
];

const at=k=>D.stages.findIndex(s=>s.includes(k));
const mapMarks=D.marks.map(item=>{
 const matched=D.steps.filter(m=>[m.callLocation,m.defLocation].some(l=>l&&l.filePath===item.filePath&&l.line===item.line));
 if(!matched.length)throw Error('No step for '+item.title);
 return matched;
});
function route(){
 return D.steps.filter(m=>{
  const k=m.key;
  if(at(k)!==2)return true;
  if(mode===0)return ['budget','menu','menu_ret','check','skip'].includes(k);
  if(k==='skip'||(mode===1&&['commit','commit_ret'].includes(k)))return false;
  return !exits.includes(k)||k===exits[exit];
 }).map(m=>m.key);
}
function settle(k){
 if(at(k)!==2)return;
 if(k==='skip')mode=0;
 else if(['commit','commit_ret'].includes(k))mode=2;
 else if(mode===0&&!route().includes(k))mode=1;
 if(exits.includes(k)){exit=exits.indexOf(k);if(exit)mode=1}
 if(mode!==1)exit=0;
}
function pick(k,show=true,which=0){
 if(at(k)===5)h=23;
 if(at(k)===0)h=0;
 settle(k); key=k; side=which; fold=true; render();
 if(show&&mobile.matches)$('detail').classList.add('pop');
}
function scenario(n){
 mode=n;exit=0;
 if(!route().includes(key)){key=mode===0||key==='skip'?'check':'purchase';side=0}
 hideDetail();render();
}
function setTab(n){tab=n;hideDetail();render()}
function hideDetail(){$('detail').classList.remove('pop')}
function step(n){
 const a=route(),i=a.indexOf(key)+n;
 if(i>=0&&i<a.length)pick(a[i]);
}
function time(n){
 h=Math.max(0,Math.min(23,n));
 if((at(key)===5&&h!==23)||(at(key)===0&&h!==0)){key='join';side=0}
 render();
}
function press(label,action,on){return `<button aria-pressed="${on}" onclick="${action}">${label}</button>`}
const link=(k,s)=>`<button class="jump" onclick="jump('${k}')">${s}</button>`;
function jump(k){$('dialog').close();chapter('hour');pick(k)}
function flowPick(k){
 if(k==='remember')mode=1;
 pick(k);
}
function flow(){
 const yes=mode>0,buy=mode===2,last=h===23;
 const ix=at(key);
 let s=`<div class="flow"><svg viewBox="0 0 514 541" role="group" aria-label="逐时探测流程">`;
 const colors=['#0a8269','#bfcac7','#ba712b'];
 s+='<defs>'+colors.map((c,i)=>`<marker id="a${i}" markerWidth="5" markerHeight="5" refX="4.8" refY="2.5" orient="auto"><path d="M0 0L5 2.5L0 5Z" fill="${c}"/></marker>`).join('')+'</defs>';
 function wire(d,on=true,repeat=false){
  const i=on?(repeat?2:0):1;
  s+=`<path d="${d}" stroke="${colors[i]}" stroke-width="${on?2.1:1.35}" fill="none" marker-end="url(#a${i})" ${on?'':'stroke-dasharray="4 3"'}/>`
 }
 function line(x,y,t,on=true){
  s+=`<text x="${x}" y="${y}" text-anchor="middle" fill="${on?'#166858':'#738886'}" font-size="13">${t}</text>`;
 }
 function box(k,x,y,w,t,on=true,sel=k===key,round=false){
  let bg=sel?'#0b6a58':on?(round?'#fff2db':'#edf6ef'):'#f4f6f5';
  s+=`<g role="button" tabindex="0" aria-label="${t}" data-key="${k}" onclick="flowPick('${k}')" onkeydown="if(event.key==='Enter')flowPick('${k}')" ondblclick="full()">
  <rect x="${x-w/2}" y="${y}" width="${w}" height="34" rx="${round?17:7}" stroke="${sel?'#0a624f':on?(round?'#d5ae72':'#9dbfb2'):'#d6ddda'}" fill="${bg}"/>
  <text x="${x}" y="${y+22.5}" fill="${sel?'white':on?'#193c38':'#627574'}" text-anchor="middle" font-size="15.2" font-weight="${sel?650:500}">${t}</text></g>`;
 }
 wire('M233 40V55');wire('M233 89V105');
 wire('M147 122H103V161',yes);wire('M319 122H383V161',!yes);
 wire('M103 195V213',yes);wire('M103 247V278',buy);wire('M192 230H265V278',mode===1);
 wire('M383 195V262H396V278',!yes);
 wire('M103 312V325H232V342',buy);wire('M265 312V325H232V342',mode===1);
 wire('M396 312V325H232V342',!yes);
 wire('M232 376V396');wire('M210 413H252');wire('M350 430V440H233V454',last);
 wire('M233 488V503',last);wire('M448 413H485V72H362',!last,true);
 line(83,146,'是',yes);line(405,146,'否',!yes);line(81,266,'是',buy);line(240,221,'否',mode===1);
 s+=`<text transform="translate(476 238) rotate(-90)" text-anchor="middle" fill="${last?'#687d78':'#975019'}" font-size="13">${last?'循环结束':'回到下一小时 · h = '+(h+1)}</text>`;
 line(139,451,last?'已满 24 小时':'满 24 小时后',last);
 box('day',233,6,257,'日初 · 120 行量测与起始树',true,ix===0);
 box('leader',233,55,258,'评分、换树判断与获取报价',true,ix===1||['budget','menu','menu_ret'].includes(key));
 box('check',233,105,172,'有未解问题且有预算？',true,key==='check',true);
 const stage=D.stages[2], solving=stage.slice(stage.indexOf("forecast"),stage.indexOf("evidence")).includes(key);
 box('order',103,161,174,'求解并记录预测证据',yes,solving||['remember','evidence'].includes(key));
 box('skip',383,161,137,'跳过求解',!yes);
 box('purchase',103,213,178,'收到非空订单？',yes,key==='purchase',true);
 box('commit',103,278,155,'成交 · 记账',buy,key.startsWith('commit'));
 box('remember',265,278,133,'空单 · 不记账',mode===1,false);
 box('skip',396,278,114,'空单 · 跳过',!yes,false);
 box('deliver',232,342,285,'推进电池状态 · 4 × 15 分钟',true,ix===3);
 box('hours',120,396,180,'① 潮流与读表',true,ix===4&&!key.startsWith('join'));
 box('join',350,396,196,'② 追加至 '+(121+h)+' 行',true,key.startsWith('join'));
 box('rescore',233,454,273,'最后一次评分 · 144 行',last,['rescore','probe_ret'].includes(key));
 box('dual',233,503,273,'双起点改进、选树与评价',last,ix===5&&!['rescore','probe_ret'].includes(key));
 return s+'</svg></div><div class="smallnote">实线为所选路径。成交时也会记录反馈。点击灰色分支可切换情形，双击节点展开源码。</div>';
}
function sequence(){
 const page=at(key),active=route(),keys=D.stages[page].filter(k=>active.includes(k));
 const ids=Object.keys(P).filter(id=>keys.some(k=>[M[k].from,M[k].to].includes(id)));
 const x=k=>(ids.indexOf(k)+.5)*100/ids.length;
 let v='<div class="stages">'+stages.map((s,i)=>press(s,`pick('${D.stages[i][0]}',false)`,i===page)).join('')+'</div>';
 if(page===2&&mode===1)v+=`<div class="sub">求解器出口　<select id="exit" onchange="changeExit(this.selectedIndex)">${['有候选但未成交','空菜单','无候选且短名单未成交'].map((t,i)=>`<option ${exit===i?'selected':''}>${t}</option>`).join('')}</select></div>`;
 v+='<div class="lanes">'+ids.map(l=>`<div>${roles[l]}<small>${P[l]}</small></div>`).join('')+'</div><div class="rows">';
 const labels={again:'条件分支 · 仅在重新提问时执行以下三步',clear:'共同路径 · 继续准备本小时的采购判断',control:'每小时重复 4 次 · 以下调用和返回表示一个时段',soc:'四个时段结束',rescore:'24 小时循环结束后才执行',runN:'先改进 N。L 与 N 起点不同时复用同一套函数再跑一遍'};
 for(const k of keys){
  let m=M[k],a=x(m.from),b=x(m.to),ret=m.style==='reply',dir=a>b?-1:1;
  if(labels[k])v+='<div class="cond">'+labels[k]+'</div>';
  let g=ids.map(i=>`<line x1="${x(i)}%" x2="${x(i)}%" y1="0" y2="28" stroke="#bad1ca" stroke-dasharray="3 2"/>`).join('');
  if(a===b)g+=`<svg x="${a}%" y="2" height="22" width="33"><path d="M0 2H23V18H0" stroke="currentColor" fill="none" stroke-width="1.5"/><path d="M0 18l7 -4v8Z" fill="currentColor"/></svg>`;
  else g+=`<line x1="${a}%" x2="${b}%" y1="14" y2="14" stroke="currentColor" stroke-width="1.6" ${ret?'stroke-dasharray="5 4"':''}/><svg x="${b}%" y="9" width="1" height="10" style="overflow:visible"><path d="M0 5l${-dir*9} -5v10Z" fill="currentColor"/></svg>`;
  v+=`<button class="arrow ${ret?'reply':''}" aria-pressed="${k===key}" data-key="${k}" onclick="pick('${k}')" ondblclick="full()"><small>${pad(active.indexOf(k)+1)}</small><span>${esc(m.label)}</span><svg aria-hidden="true">${g}</svg></button>`;
 }
 return v+'</div><div class="smallnote">实线表示调用，虚线表示返回。左右方向键可以跨阶段前进或后退。</div>';
}
function changeExit(i){exit=i;pick(exits[i],false)}
function fieldsView(){
 const t=120+h;
 return `<div class="shape"><div class="between"><strong>M2p_1 · 74 个电表</strong><small>第 ${h+1} 小时</small></div>
 <div class="dims"><code>P · Q · Y</code><b>${t} × 74</b><span>→</span><b>${t+1} × 74</b>
 <code>V0sq · Ppcc · Qpcc</code><b>${t}</b><span>→</span><b>${t+1}</b></div>
 <div class="tape" aria-label="120 小时历史和 24 小时探测"><i></i><i style="width:${h/144*100}%"></i><i></i></div>
 <small>前 120 行被动量测 · 追加 ${h} 行后，再读本小时 1 行</small></div><div class="rows">`+fields.map(([k,title,shape,why])=>
 `<button class="datum" aria-pressed="${k===key}" onclick="pick('${k}')" data-key="${k}"><span class="between"><strong>${title}</strong><code>${k==='join'?(120+h)+' → '+(121+h)+' 行':shape}</code></span><span>${why}</span></button>`).join('')+'</div>';
}
function bookmarks(){
 let s='<div class="sub">按调用层级展开。第 477 行有两次调用，各有独立的跳转入口。</div><div class="rows">';
 D.marks.forEach((item,i)=>{
  const no=item.title.split(' ')[0],title=item.title.slice(no.length+1);
  const matches=mapMarks[i].filter(m=>m.key!=='skip');
  for(const m of matches){
   const def=+(m.defLocation?.filePath===item.filePath&&m.defLocation.line===item.line);
   let t=matches.length>1?(m.key==='hours'?'① 模拟并读表 · hours':'② 追加小时量测 · join'):title;
   s+=`<button class="record" style="padding-left:${13+9*(no.split('.').length-1)}px" aria-pressed="${m.key===key&&(!m.callLocation||side===def)}" onclick="pick('${m.key}',true,${def})" data-key="${m.key}"><code>${no}</code>${esc(t)}<small>${name(item.filePath)} · ${item.line}</small></button>`;
  }
 });
 return s+'</div>';
}

function locationOf(m){return (side?m.defLocation:m.callLocation)||m.defLocation||m.callLocation}
function scope(f,n){return D.defs[f].filter(([a,b])=>n>=a&&n<=b).map(d=>d[2]).join('.')}
function code(l,all=false){
 const f=l.filePath,n=l.line,src=D.src[f],focus=f==='topo/runs/probe_cert.py'&&n===471&&key==='deliver'&&side===0&&fold&&!all;
 const indices=focus?[451,453,458,464,468,469,471,477]:src.map((_,i)=>i+1).filter(i=>all||i>=n-4&&i<=n+6);
 return indices.map((i,j)=>{
  let s=src[i-1],ix=s.indexOf('#'),a=ix===-1?s:s.slice(0,ix),b=ix===-1?'':s.slice(ix);
  const gap=j&&i>indices[j-1]+1?'<div class="gap"><span class="ln">···</span></div>':'';
  if(focus){a=a.trimEnd();b=''}
  const hilite=esc(a).replace(/\b(if|else|def|for|and|or|return|import|assert|elif|not|from|None|in|True|False|class|break)\b/g,'<b>$1</b>');
  return gap+`<div class="${i===n?'sel':''}" data-line="${i}"><span class="ln">${i}</span><span class="src">${hilite}<i>${esc(b)}</i></span></div>`;
 }).join('');
}
function center(box,target,ratio=.43){
 if(!target)return;
 const b=box.getBoundingClientRect(),t=target.getBoundingClientRect();
 box.scrollTop+=t.top-b.top-(box.clientHeight-t.height)*ratio;
}
function pair(a,b,t,u){
 return press(t,`pick('${a}')`,key===a)+press(u,`pick('${b}')`,key===b)
}
function detail(){
 const m=M[key],loc=locationOf(m),f=loc.filePath,n=loc.line,def=loc===m.defLocation;
 let path=route(),i=path.indexOf(key),desc=text[key];
 if(!desc&&key.endsWith('_ret'))desc=text[m.callerKey];
 if(!desc)desc=m.defTitle||m.label;
 if(def&&m.callLocation)desc=m.defTitle+'。'+(key==='deliver'?'本例按 M2p 配置定位到 Microgrids，而非同名的普通住户实现。':text[key]||'');
 if(key==='hours'||key==='join'||key==='join_ret')desc+=' 当前小时从 '+(120+h)+' 行追加至 '+(121+h)+' 行。';
 let note='';
 if(['hours','join'].includes(key))note=pair('hours','join','① sim.hours','② join');
 if(['increment','delivered'].includes(key))note=pair('delivered','increment','交付量 deliv','量测增量 dp');
 if(['order_ret','evidence','remember','purchase'].includes(key))note=pair('order_ret','remember','订单返回值','反馈记录');
 if(key==='deliver'&&!def)note=press(fold?'显示连续源码':'只看关键缩进','fold=!fold;detail()',fold);
 if(key==='solve'||exits.includes(key))note+=exits.map((k,i)=>press(['常规出口','空菜单','无可行候选'][i],`pick('${k}')`,key===k)).join('');
 if(zoom[key]){
  let [p,r]=zoom[key];
  note+=`<button onclick="source('${p}',${r})">关联代码 · ${name(p)} L${r} ↗</button>`;
 }
 if(['summary','hourly'].includes(key))note+=pair('summary','hourly','成交小时','逐小时记录');
 const kind=m.style==='reply'?'返回':m.kind==='entry'?'入口':m.kind==='call'?'调用':'语句';
 let parent=m.callerKey;
 $('detail').innerHTML=`<div class="lead">
 <div class="between"><div class="over">${stages[at(key)]} &nbsp; / &nbsp; ${kind} &nbsp; ${pad(i+1)} · ${path.length}</div>
 <div class="arrows"><button onclick="step(-1)" ${i===0?'disabled':''} aria-label="上一步">←</button><button onclick="step(1)" ${i===path.length-1?'disabled':''} aria-label="下一步">→</button><button class="mobile" onclick="hideDetail()">收起 ×</button></div></div>
 <h2>${esc(m.label)}</h2><p>${esc(desc)}</p></div><div class="links">${note}</div>
 <div class="between pick"><div class="seg">${m.callLocation?press(m.defLocation?'调用点':kind+'位置','side=0;detail()',!def):''}${m.defLocation?press('函数定义','side=1;detail()',def):''}</div>
 ${parent?`<button onclick="pick('${parent}')">↰ 回到${m.style==='reply'?'调用点':'上层调用'}</button>`:''}</div>
 <div class="editor"><div class="file between"><code>${esc(f)} · L${n}</code><button onclick="full()">完整文件 ↗</button></div><div class="code" id="snippet">${code(loc)}</div></div>
 <div class="meta between"><code>${esc(scope(f,n))}()</code><button class="outline" id="copy" onclick="copyLine()">复制位置</button></div>`;
 center($('snippet'),$('snippet').querySelector('.sel'));
}
async function copyLine(){
 const l=locationOf(M[key]),s=l.filePath+':'+l.line;
 try{await navigator.clipboard.writeText(s);$('copy').textContent='已复制'}
 catch{article('源码位置',`<code>${s}</code>`)}
}
function render(){
 $('h').value=h;$('earlier').disabled=!h;$('later').disabled=h===23;
 $('hourLabel').textContent='第 '+(h+1)+' 小时 · h = '+h;
 $('counter').textContent=(120+h)+' → '+(121+h)+' 行';
 $('routes').innerHTML=modes.map((t,i)=>press(t,'scenario('+i+')',mode===i)).join('');
 $('hint').textContent=hints[mode];
 $('tabs').innerHTML=tabs.map((t,i)=>press(t,'setTab('+i+')',tab===i)).join('');
 const old=$('body').querySelector('.rows')?.scrollTop||0;
 $('body').innerHTML=[flow,sequence,fieldsView,bookmarks][tab]();
 const rows=$('body').querySelector('.rows');
 if(rows){
   rows.scrollTop=old;
   let chosen=rows.querySelector('[aria-pressed=true]');
   if(chosen&&(chosen.getBoundingClientRect().top<rows.getBoundingClientRect().top||chosen.getBoundingClientRect().bottom>rows.getBoundingClientRect().bottom))center(rows,chosen);
 }
 detail();
}
function modal(title,content,wide=false){
 $('dialog').classList.toggle('wide',wide);
 $('dialogName').textContent=title;$('content').innerHTML=content;
 if(!$('dialog').open)$('dialog').showModal();
 $('content').scrollTop=0;
}
function article(title,content){modal(title,'<div class="article">'+content+'</div>')}
function source(filePath,line){
 modal(filePath+' · L'+line,`<div class="editor"><div class="code" id="all">${code({filePath,line},true)}</div></div>`,true);
 center($('all'),$('all').querySelector('.sel'),.3);
}
function full(){let l=locationOf(M[key]);source(l.filePath,l.line)}
function search(){
 article('定位步骤、文件或函数','<input id="q" placeholder="例如 477、deliver、alg1.py、重选" aria-label="搜索"><div id="hits"></div>');
 const q=$('q');q.focus();
 q.oninput=()=>{
  let term=q.value.trim().toLowerCase(),rows=[];
  for(const m of D.steps){
    const a=m.callLocation||m.defLocation,b=m.defLocation;
    const t=[m.label,m.key,a.filePath,a.line,b?.line,b?.filePath,scope(a.filePath,a.line),b?scope(b.filePath,b.line):''].join(' ').toLowerCase();
    if(t.includes(term))rows.push(`<button class="record" onclick="jump('${m.key}')">${esc(m.label)}<small>${name(a.filePath)} · ${a.line}</small></button>`);
  }
  for(const [part,nodes] of Object.entries(D.guide)){
    nodes.forEach((m,i)=>{
      if([m.name,m.transfer,m.body,m.filePath].join(' ').toLowerCase().includes(term))
        rows.push(`<button class="record" onclick="$('dialog').close();chapter('${part}',${i})">${esc(m.name)}<small>${name(m.filePath)} · ${m.line}</small></button>`);
    });
  }
  for(const [p,defs] of Object.entries(D.defs)){
    if(!term||p.toLowerCase().includes(term))rows.push(`<button class="record" onclick="source('${p}',1)"><code>${p}</code></button>`);
    for(const [n,,fn] of defs)if(fn.toLowerCase().includes(term))rows.push(`<button class="record" onclick="source('${p}',${n})"><code>${scope(p,n)}</code><small>${name(p)} · ${n}</small></button>`);
  }
  $('hits').innerHTML=rows.join('')||'无匹配项';$('hits').scrollTop=0;
 };
 q.oninput();
}
function trace(caseId='M2p_1',i=0){
 const rows=D.paired[caseId],r=rows[i];
 const val=(n,d=2)=>n===null?'—':n.toFixed(d);
 article('前三小时 · 同一真实拓扑起点',`
 <p>第 8 项检查以种子 81 的真实拓扑作为共同起点，两端用同样的 120 小时量测。这里列出已核对的逐时记录。选择算例和小时可查看采购、交付与结算。</p>
 <div class="seg traceChoice">${Object.keys(D.paired).map(k=>press(k==='A1_0'?'A1_0 · 住户':'M2p_1 · 微电网',`trace('${k}',${i})`,k===caseId)).join('')}</div>
 <div class="seg traceChoice">${rows.map((r,j)=>press('第 '+r.hour+' 小时',`trace('${caseId}',${j})`,i===j)).join('')}</div>
 <div class="traceGrid">
 ${[['未解问题',r.open,'个'],['下单电表',r.ordered,'个'],['新增量测',120+i+' → '+(121+i),'行'],['承诺',val(r.cost),'元'],['结算',val(r.settled),'元'],['交付',val(r.delivered,4),'kWh']].map(([name,value,unit])=>`<div><small>${name}</small><strong>${value}</strong> ${unit}</div>`).join('')}
 </div>
 <p>本小时${r.status===null?'跳过采购求解。':`参与者共报出 ${r.offered} 个非零选项，运营方保留 ${r.kept} 个备选项。短名单目标值为 ${val(r.short6,3)}，最终净收益 J 为 ${val(r.value,3)}。全菜单求解记录状态为 <code>${esc(r.status)}</code>，上界为 ${val(r.bound,3)}。`}</p>
 ${r.status==='16'?'<p><b>状态 16 · 达到工作量上限</b>　两侧选择一致，当前上界仍高于已得收益。短名单收益与最终 J 在日志中精确到三位小数时相同。此时无法由记录证明全菜单最优。</p>':''}
 <p>日预算扣减承诺额，结算按实际交付计算。两者本小时相差 ${val(r.cost-r.settled,4)} 元。</p>
 <p>${ref('check_equivalence.py',278,'真实树入口')} ${ref('topo/runs/probe_cert.py',313,'短名单与全菜单')} ${ref('topo/runs/probe_cert.py',475,'扣减预算')}</p>
 <p class="boundary">此处为替代负荷数据的三小时功能对照。每个模型的求解工作量上限为 20。实际从估计树出发时，问题集、订单和后续读数都可能改变。</p>
 <button class="jump" onclick="checks()">查看全部核验范围 ↗</button>`);
}
function compare(){
 article('两种空单留下了什么？',`<table><thead><tr><th>本小时</th><th>无未解问题</th><th>求解后空单</th><th>成交</th></tr></thead><tbody>
 <tr><td>计算报价</td><td>是</td><td>是</td><td>是</td></tr>
 <tr><td>进入 order</td><td>否</td><td>是</td><td>是</td></tr>
 <tr><td>订单 u</td><td>None</td><td>None</td><td>非零向量</td></tr>
 <tr><td>solver 记录</td><td>无</td><td>有</td><td>有</td></tr>
 <tr><td>反馈 last</td><td>空字典</td><td>按零向量估计</td><td>按成交量估计</td></tr>
 <tr><td>承诺成本</td><td>0</td><td>0</td><td>按报价计算</td></tr>
 <tr><td>新增量测</td><td>1 行</td><td>1 行</td><td>1 行</td></tr>
 </tbody></table>
 <p>${link('check','判断是否求解')} ${link('remember','看反馈记录')} ${link('deliver','看公共交付路径')} <button class="jump" onclick="trace()">查看前三小时的核对记录 ↗</button></p>
 <h3>为什么默认例子中不列“预算耗尽”？</h3>
 <p>M2p 的电池功率上限为 6 kW，报价按一小时、最高 4 元/kWh 计算，每小时最多选 12 个电表。因此每小时承诺成本最多 12 × 6 × 4 = 288 元，全天最多 6,912 元，分别低于 2,000 元与 30,000 元的默认上限。这是根据配置推算的上界。</p>
 <p>第 453 行也会在预算不超过 10⁻⁶ 元时跳过求解。换用更紧预算时才需要考虑这一分支。</p>
 ${ref('alg2.py',63,'预算')} ${ref('topo/runs/main_cases.py',510,'M2p 配置')} ${ref('topo/runs/main_cases.py',102,'电池功率')} ${ref('topo/runs/households.py',431,'报价金额')} ${ref('topo/method/probe.py',43,'单价')} ${ref('topo/runs/probe_order_exact.py',246,'电表数限制')}
 <h3>空单也可能改变读数</h3><p>第一小时还没有历史订单。若前面的订单改变了当前电池电量，即使本小时没有下单，实际负荷也可能偏离全程被动轨迹。要区分用于结算的 deliv 和用于模拟量测的 dp。</p>
 ${link('delivered','交付量 deliv')} ${link('increment','量测增量 dp')}`);
}
function ref(p,n,t){return `<button class="jump" onclick="source('${p}',${n})">${t} ↗</button>`}
function checks(){
 const s=D.stats;
 article('V3 · 修复与核验',`<p>以 <code>a6138612</code> 为基线，网页读取修订版 <code>${D.revision.slice(0,8)}</code> 的 ${s.files} 个 Python 文件。折叠的 <code>topo/</code> 与基线逐文件一致。</p>
 <h3>怎样判断这份独立版够不够用？</h3>
 <p>单例和批处理入口能串起量测、被动辨识、逐时采购、日终重选与评价。适合读代码，或在给定环境中运行个案。完整研究复现仍取决于输入、求解版本和起始树。对照脚本还需要仓库里的 ptid 和 experiments。</p>
 <h3>修正了哪些结果风险？</h3>
 <table><thead><tr><th>环节</th><th>问题与处理</th><th>代码</th></tr></thead><tbody>
 <tr><td>历史起点</td><td>原调用把空列表传给预算。改为按名称传参，检查 WGT 起点、时长、待决项和逐时记录。</td><td>${ref('check_equivalence.py',517,'调用')}${ref('check_equivalence.py',358,'起点')}</td></tr>
 <tr><td>数据来源</td><td>按实际读取路径核对四个文件，变更后清除缓存。安装时先检查副本，缺文件时保留原数据。</td><td>${ref('datafp.py',56,'摘要')}${ref('setup_data.py',48,'安装')}</td></tr>
 <tr><td>批次复用</td><td>核对干净的 Git 提交、数据、设置、对照组和必需指标。失败任务写入错误行。没有柜后电表时，柜后路径率显示横线。</td><td>${ref('run_all.py',36,'匹配')}${ref('run_all.py',56,'完整性')}${ref('cases.py',87,'分母')}</td></tr>
 <tr><td>状态与间隙</td><td>被动调用退出时恢复原窗口。对停止求解的记录，单列未知间隙，避免误计为超过门槛。</td><td>${ref('run_case.py',63,'窗口')}${ref('alg1.py',136,'统计')}</td></tr>
 <tr><td>数值环境</td><td>初查发现两端 OpenBLAS 实际为 24 与 1 线程。核验入口现先固定为单线程，再导入数值库。</td><td>${ref('check_equivalence.py',D.defs['check_equivalence.py'].find(d=>d[2]==='comparison_threads')[0],'线程')}</td></tr>
 </tbody></table>
 <h3>对照结果 · 2026 年 12 月 25 日</h3>
 <p>45 项回归与 5 项快速检查通过。小型算例在有、无漏测负荷两种设置下都核对了 24 小时和 DUAL。下表列出从镜像计划读取 WGT 起点时，两侧进入探测日之前的检查。</p>
 <table><thead><tr><th>种子 81</th><th>P、Q、Y 形状</th><th>起始线路数</th><th>两侧输入</th></tr></thead>
 <tbody><tr><td>A1_0</td><td>120 × 52</td><td>17</td><td>一致</td></tr><tr><td>M2p_1</td><td>120 × 74</td><td>26</td><td>一致</td></tr></tbody></table>
 <p>另三个向量各长 120。比较形状、类型、内容摘要、起始树和预算。此项止于 probe_day 入口。${ref('check_replay_inputs.py',23,'查看核对代码')}</p>
 <p>另从真实拓扑起步核对前三小时。初查 A1_0 第 2 笔承诺额分别为 54.50 和 55.26 元。统一数值库线程后两侧均为 55.264466 元。A1_0、M2p_1 各三小时的菜单、订单、交付、反馈与追加后的量测摘要逐项一致。M2p_1 的三次全菜单求解均达到工作量上限。</p>
 <button class="jump" id="showTrace" onclick="trace()">逐小时查看两例核对记录 ↗</button>
 <p class="boundary">本机 EDP 负荷文件 MD5 以 2c6c5408 开头，研究记录为 5dc6d799。三份光伏文件一致。Gurobi 使用 13.0.3，声明版本为 13.0.0。尚未从两份 WGT 估计起点核对完整 24 小时、DUAL 与认证，图中三种路径为可选示例。</p>
 <h3>网页与插件</h3>
 <p>${s.messages} 条消息、${s.blocks} 个控制块和 ${s.bookmarks} 个书签对应 ${s.anchors} 个位置。核对了 ${s.calls} 处调用和关键分支。导览另有 ${Object.values(D.guide).flat().length} 个源码位置。</p>
 <p>${D.verified?'已在隔离 Cursor 工作区导入时序图和书签，并回读结构、位置与状态。':'当前页面为离线构建，未执行 IDE 回读。'} 可在时序图中选择流程投影查看分支。网页双击流程节点可读完整文件，按 / 查找函数，左右键切换步骤。</p>
 <p><code>standalone · ${D.tree}</code></p>`);
}
$('h').oninput=e=>time(+e.target.value);
$('earlier').onclick=()=>time(h-1);$('later').onclick=()=>time(h+1);
$('checks').onclick=checks;$('compare').onclick=compare;$('searchBtn').onclick=search;
$('close').onclick=()=>$('dialog').close();
mobile.addEventListener('change',hideDetail);
document.addEventListener('keydown',e=>{
 if($('dialog').open||e.target.matches('input,select')||e.altKey||e.ctrlKey||e.metaKey)return;
 if(e.key==='Escape')hideDetail();
 if(e.key==='/'){e.preventDefault();search()}
 if(e.key==='ArrowLeft'||e.key==='ArrowRight'){e.preventDefault();moveGuide(e.key==='ArrowLeft'?-1:1)}
});
$('version').textContent='a6138612 → '+D.revision.slice(0,8)+'  ·  BookmarkAI 2026.2.0';
chapter(location.hash.slice(1),0,false);
window.addEventListener('hashchange',()=>chapter(location.hash.slice(1),0,false));
