'use strict';
const $=s=>document.querySelector(s), $$=s=>[...document.querySelectorAll(s)];
const {src,symbols,keys,rev}=JSON.parse($('#snapshot').textContent);
const github='https://github.com/tutu-er/Topo/blob/';
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const icon=k=>'<svg aria-hidden="true"><use href="#'+k+'"/></svg>';
const pad=n=>String(n).padStart(2,'0');
const setPressed=(el,ok)=>{el.setAttribute('aria-pressed',ok);el.classList.toggle('on',ok)};
function refs(s){
  return s.replace(/\[\[([\w/]+):(\d+)(?:-(\d+))?(?:\|([^\]]+))?\]\]/g,(_,key,a,b,label)=>{
    const path=keys[key], loc=a+(b?'–'+b:'');
    if(!src[path] || Number(b||a)>src[path].length)throw Error('Bad source '+key+' '+loc);
    return '<button type="button" class="ref" data-file="'+path+'" data-a="'+a+'" data-b="'+(b||a)+'" title="'+path+' · '+loc+'">'+icon('script')+
      (label?esc(label):key+'.py <sub>'+loc+'</sub>')+'</button>';
  });
}
$('main').innerHTML=refs($('main').innerHTML);
const sections=$$('main section');
$('#nav').innerHTML=sections.map((p,i)=>(p.dataset.group?'<h4>'+p.dataset.group+'</h4>':'')+'<a href="#'+p.id+'"><span>'+pad(i+1)+'</span>'+p.dataset.title+'</a>').join('');
$$('.record').forEach(el=>{
  const [path,range]=el.dataset.note.split(':');
  el.href=github+'aa1f08ff651ee6b2f52f817ab1a65891e05fc037/topology_study/experiments/node_miqp/'+path+'#L'+range.replace('-','-L');
  el.target='_blank';el.rel='noopener noreferrer';
});
function mobileMenu(open){
  document.body.classList.toggle('opened',open);
  $('#cover').hidden=!open;$('.menuButton').setAttribute('aria-expanded',open);
}
$('.menuButton').onclick=()=>mobileMenu(!document.body.classList.contains('opened'));
$('#cover').onclick=()=>mobileMenu(false);
$('#rail').onclick=e=>{if(e.target.closest('a'))mobileMenu(false)};
// Hash routes are useful when returning to a particular chapter in the offline file.
function go(){
  const id=location.hash.slice(1);
  const page=sections.find(s=>s.id===id)||sections[0], i=sections.indexOf(page);
  sections.forEach(s=>s.classList.toggle('active',s===page));
  $$('#nav a').forEach(a=>a.hash==='#'+page.id?a.setAttribute('aria-current','page'):a.removeAttribute('aria-current'));
  $('#current').textContent=page.dataset.title;
  document.title=page.dataset.title+' · PROP 配网拓扑辨识';
  function link(p,t){return '<a href="#'+p.id+'"><small>'+t+'</small>'+p.dataset.title+'</a>'}
  $('#pager').innerHTML=(i?link(sections[i-1],'← 上一章'):'')+link(sections[i+1]||sections[0], i===sections.length-1?'回到首页 ↑':'下一章 →');
  mobileMenu(false);
  window.scrollTo(0,0);
}
window.addEventListener('hashchange',go);
$('#skip').onclick=e=>{e.preventDefault();$('main').focus()};
const drawings={
  case:'<path d="M9 14 24 6l15 8-15 8z" fill="currentColor" fill-opacity=".09"/><path d="m9 20 15 8 15-8M9 26l15 8 15-8M9 32l15 8 15-8"/>',
  data:'<rect x="6" y="8" width="36" height="32" rx="4"/><path d="M6 16h36M6 24h36M6 32h36M16 16v24m9-24v24m9-24v24"/><path d="M10 12h1m4 0h1" stroke-width="2.2"/>',
  tree:'<path d="M24 10v7H12v7m12-7h12v17M12 30v4H6v4m6-4h7v4"/><circle cx="24" cy="7" r="3"/><circle cx="12" cy="27" r="3"/><circle cx="6" cy="41" r="3"/><circle cx="19" cy="41" r="3"/><circle cx="36" cy="37" r="3"/>',
  probe:'<path d="M6 25h9l5-11 7 21 5-10h10M9 17a16 16 0 0 1 29-2M39 8l-1 7-7-1M39 32a16 16 0 0 1-29 1M9 40l1-7 7 1"/>',
  dual:'<path d="M10 11v10h14v6m14-16v10H24"/><circle cx="10" cy="8" r="3"/><circle cx="38" cy="8" r="3"/><circle cx="24" cy="35" r="8"/><path d="m20 35 3 3 5-6"/>',
  out:'<path d="M13 5h15l9 9v29H11V5zM28 5v10h9M17 22h13M17 29h13M17 36h7"/>'
};
const stages={
  setup:['case','构造算例','case()','确定网络、用户和仿真时段','用布局、种子和抽样编号构造 Case。这里选用含光储微网的 M2p 双柜并列网络。真实分组用于生成潮流和事后评估。','[[cases:27-36|cases.case]] [[main_cases:516-540|make_main]]','map'],
  read:['data','生成读数','hours()','把 15 分钟数据变成小时读数','每个小时先模拟 4 次交流潮流，再对读数取平均、加电表误差。输出 P、Q、Y 三个矩阵及三个源端序列。','[[node_study:209-228|Simulator.hours]] [[node_study:181-195|Meters.read]]','data'],
  fit:['tree','初始辨识','start()','用 120 小时的读数建立起始树','先判断未计量负荷，再投票建池、求解并逐轮改树。返回模拟器、历史观测、树与评估摘要，探测日沿用这份历史。','[[alg2:169-192|alg2.start]] [[node_probe2:252-284|refit]]','identify'],
  main:['tree','被动辨识','algorithm1()','用 192 小时的读数搜索拓扑','按完整的 8 天观测计算信息量，做初树选择、迭代换线、移叶及柜线认证。输出首轮状态和每轮改动。','[[run_case:32-43|x0]] [[alg1:149-193|alg1.algorithm1]]','identify'],
  probe:['probe','逐时探测','probe_day()','第 6 天，每小时只追加一行观测','用已有数据重算竞争树的分差，再决定是否下单。实际执行后的读数进入下一小时，24 次循环把 120 行历史扩展到 144 行。','[[probe_cert:426-477|probe_cert.probe_day]] [[alg2:137-166|alg2.day]]','probe'],
  dual:['dual','日终比选','dual()','用同一份 144 小时数据精修两棵树','一路重新建树，一路从最后的工作树出发。分别精修后留下 H 更小者，平局取重新建树的一路。结果文件保存所选路径和分数。','[[alg2:103-134|alg2.dual]] [[run_case:68-89|写入摘要]]','results'],
  save:['out','评估保存','side()','保存探测前的起点评估','给出起始树、求解统计和与真值对照的指标。此命令在探测日之前结束，不产生逐时订单或 DUAL 结果。','[[run_case:63-67|起点分支]] [[run_case:80-89|side]]','results'],
  plain:['out','评估保存','accuracy()','对照真实分组并保存','把估计的电表分组和真实拓扑比较，输出 MAST、整路径正确率、柜线、F1、证书和求解统计。','[[cases:53-71|accuracy]] [[run_case:159-165|写入 JSON]]','results']
};
const modes={
  plain:[['setup','read','main','plain'],'','默认运行使用 8 个被动日。改用 --days 6 可以单独得到 6 + 0 对照。'],
  start:[['setup','read','fit','save'],' --start','从 6 天算例中取前 5 天建立探测起点。--days 5 走纯被动封装，输出的认证字段组织不同。'],
  probe:[['setup','read','fit','probe','dual'],' --probe','图中展示 5 + 1 主线。默认命令先单独算 6 + 0 被动对照，再跑主线。加 --only-ladder 可跳过对照。']
};
let route='probe';
function setStep(idx){
  const s=stages[modes[route][0][idx]];
  $$('.stage').forEach((b,j)=>setPressed(b,j===idx));
  const title=s[3];
  $('#stepBody').innerHTML=refs('<h3><span class="stepn">'+pad(idx+1)+'</span>'+title+'</h3><p>'+s[4]+'</p>'+s[5]+' <a class="go" href="#'+s[6]+'">展开讲解 '+icon('arrow')+'</a>');
}
function setMode(k){
  route=k;
  const [steps,cmd,note]=modes[k];
  $$('[data-mode]').forEach(b=>setPressed(b,b.dataset.mode===k));
  $('#route').innerHTML=steps.map((key,i)=>{
    const s=stages[key];
    return '<button class="stage" data-step="'+i+'"><span class="plate"><svg viewBox="0 0 48 48">'+drawings[s[0]]+'</svg></span><b>'+s[1]+'</b><small>'+s[2]+'</small></button>';
  }).join('');
  $('#cmd').textContent='python run_case.py --layout M2p --draw 0 --seed 81'+cmd;
  $('#compare').textContent=note;
  $$('.stage').forEach(b=>b.onclick=()=>setStep(+b.dataset.step));
  setStep(k==='probe'?3:2);
}
$$('[data-mode]').forEach(b=>b.onclick=()=>setMode(b.dataset.mode));setMode('probe');
const roles={
  alg1:'算法 1 的显式步骤、参数与求解状态汇总', alg2:'起点、探测日、双起点精修及统计',alg2_smoke:'12 表合成小网络的 2 + 1 检查',
  run_case:'单例分流、摘要、命令行输出',run_all:'进程池、结果复用与汇总表', cases:'算例接口、读数与准确率指标', setup_data:'复制负荷池和光伏数据',
  make_topo:'从 ptid 生成裁剪后的 topo 包',correspondence:'算法步骤与行号映射',check_equivalence:'对照研究版和独立版的设置及行为',
  physics:'径向交流潮流、仪表参数和小时平均',edp:'从 NPZ 负荷池取指定分组',sets:'集合规范化、兼容性与父子关系',labels:'去掉未计量叶后的表组',
  model:'平衡、归一化、内积矩阵与阻抗拟合',miqp:'候选池树选择、界与数值复核',builders:'九种建树方法',identify:'研究版保留的起点与迭代逻辑、加价重选',
  search:'局部搜索、节点 MIQP、加线与换线',solvelog:'按阶段记录求解状态及 H 间隙',mast:'最大一致子树的计算',probe:'预测、分离度、期望收益与电压带',
  main_cases:'固定布局、数据抽样、光储与指标',node_study:'仿真器、读数拼接、评分和节点检验',node_probe2:'重拟合、移动叶子、证书与评估',
  node_pipeline:'保留的短时设置常量，运行时再配置',node_probe:'采购设置、检查单个动作的电压带',node_roots_e2e:'为初始导入提供历史设置构造函数',
  households:'家庭与微网报价、设备状态、执行与结算',probe_cert:'问题池、工作树、反馈和 24 小时主循环',probe_order_exact:'菜单筛选、短名单枚举、全菜单优化',__init__:'包说明与初始化'
};
const basefile=p=>p.split('/').pop();
$('#files').innerHTML=['','topo/','topo/cases/','topo/method/','topo/runs/'].map(dir=>{
  const files=Object.keys(src).filter(p=>p.slice(0,p.lastIndexOf('/')+1)===dir);
  return '<details '+(!dir?'open':'')+'><summary>standalone/'+dir+' <small> · '+files.length+' 个文件</small></summary><div class="fileset">'+files.map(path=>{
    const f=basefile(path);
    return '<button class="file" data-file="'+path+'"><code>'+f+'</code><span>'+roles[f.slice(0,-3)]+'</span><small>'+src[path].length+' 行</small></button>';
  }).join('')+'</div></details>';
}).join('');
const values=arr=>arr.map(([label,value])=>'<div><small>'+label+'</small><b>'+value+'</b></div>').join('');
function clockView(){
  const h=+$('#hours').value,t=120+h,n=74,l=n+Number($('#hiddenLeaf').checked);
  $('#hourTxt').textContent=h+' / 24';
  $('#timegrid').innerHTML=Array.from({length:6},(_,d)=>'<div>'+Array.from({length:24},(_,i)=>'<i class="'+(d<5?'':(i<h?'new':'blank'))+'"></i>').join('')+'</div>').join('');
  $('#moment').textContent='当前已有 '+t+' 小时的观测。'+(h===24?'全部读数已齐，进入最后一次工作树更新与日终比选。':'下一步为第 '+(h+1)+' 个探测小时下单，决策时还看不到这一小时的执行结果。');
  $('#shape').innerHTML=values([['P · Q · Y（各）',t+' × '+n],['V0sq · Ppcc · Qpcc（各）',t+' 项'],['N = T × n',(t*n).toLocaleString('en')],['Pt · Qt（各）',t+' × '+l],['Yt',t+' × '+n],['leaves',l]]);
}
$('#hours').oninput=$('#hiddenLeaf').onchange=clockView;clockView();
const pick=new Set([0,1,2,3]);
const bases=[[0,1],[2,3]],contains=(a,b)=>b.every(i=>a.includes(i));
$('#leaves').innerHTML=Array.from({length:6},(_,i)=>'<button data-leaf="'+i+'" aria-label="电表 '+i+'">'+i+'</button>').join('');
// The sample has two fixed groups and two singleton leaves. Only the optional line varies.
function treeView(){
  const a=[...pick].sort((a,b)=>a-b);
  const bad=bases.filter(b=>b.some(i=>a.includes(i))&&!contains(a,b)&&!contains(b,a));
  const dup=bases.some(b=>String(b)===String(a));
  const ok=!bad.length&&!dup&&a.length>1&&a.length<6;
  const tuple=b=>'('+b.join(', ')+(b.length===1?',':'')+')';
  const msg=bad.length?'与 '+bad.map(tuple).join('、')+' 部分重叠，无法共同构成径向树。':dup?'已在树中，规范化会去重。':a.length===0?'空集没有下游用户，不能作为线路。':a.length===1||a.length===6?'属于基础集合，不计作新增结构线。':'可以加入。与两条既有线均为包含或互不相交的关系。';
  $('#compat').textContent=tuple(a)+'　'+msg;$('#compat').classList.toggle('bad',!!bad.length);
  $$('[data-leaf]').forEach(b=>setPressed(b,pick.has(+b.dataset.leaf)));
  const color=bad.length?'#b7541c':'#037b6a';
  const line=(x,y,a,b,tone='#7493a3',w=2)=>'<path stroke="'+tone+'" stroke-width="'+w+'" d="M'+x+' '+y+' L'+a+' '+b+'"/>';
  const groups=[...bases,[4],[5]],mean=b=>b.reduce((v,i)=>v+xs[i],0)/b.length;
  const order=ok?groups.filter(g=>contains(a,g)).concat(groups.filter(g=>!contains(a,g))).flat():[0,1,2,3,4,5];
  const xs=[0,1,2,3,4,5].map(i=>55+105*order.indexOf(i));
  const canonical=(ok?[...bases,a]:bases).slice().sort((x,y)=>x.length-y.length || x[0]-y[0]);
  $('#treeTuple').textContent='lines = ('+canonical.map(tuple).join(', ')+')';
  const x0=317.5,xa=a.length?mean(a):x0;
  let wiring='',nodes='';
  function node(x,y,r,fill){return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+fill+'" stroke="#fff" stroke-width="2"/>'}
  nodes+=node(x0,25,8,'#18394d')+'<text x="334" y="30">PCC</text>';
  if(ok){
    wiring+=line(x0,25,xa,83,color,3.3);nodes+=node(xa,83,7,color);
  }
  groups.forEach(g=>{
    const linked=ok&&contains(a,g),X=linked?xa:x0,Y=linked?83:25;
    const tone=bad.includes(g)?color:'#567888';
    const x=mean(g);
    if(g.length===2){
      wiring+=line(X,Y,x,144,tone);nodes+=node(x,144,6,tone)+'<text class="branch" text-anchor="middle" x="'+(x+47)+'" y="143">'+tuple(g)+'</text>';
      g.forEach(i=>wiring+=line(x,144,xs[i],216,tone));
    }else wiring+=line(X,Y,x,216);
  });
  xs.forEach((x,i)=>{
    nodes+=node(x,216,15,pick.has(i)?color:'#e5eff2')+'<text text-anchor="middle" x="'+x+'" y="221" style="fill:'+(pick.has(i)?'white':'#27495c')+'">'+i+'</text>';
  });
  $('#treeView').innerHTML='<svg role="img" aria-label="原分组为零一、二三。'+msg+'" viewBox="0 0 635 247">'+wiring+nodes+'</svg>';
}
$$('[data-leaf]').forEach(b=>b.onclick=()=>{const i=+b.dataset.leaf;pick.has(i)?pick.delete(i):pick.add(i);treeView()});
$$('[data-set]').forEach(b=>b.onclick=()=>{pick.clear();b.dataset.set.split(',').forEach(i=>pick.add(+i));treeView()});treeView();
const unions=c=>2**c-c-2;
$('#unionChart').innerHTML=Array.from({length:16},(_,i)=>'<button data-c="'+(i+3)+'" class="'+(i>6?'wide':'')+'" aria-label="'+(i+3)+' 个子块"><i style="height:'+Math.log(unions(i+3))*7+'px"></i>'+(i+3)+'</button>').join('');
function priceView(){
  const c=+$('#width').value;
  $('#cw').textContent=c;
  $$('[data-c]').forEach(b=>b.classList.toggle('active',+b.dataset.c===c));
  $('#counts').innerHTML=values([['候选并集',unions(c).toLocaleString('en')],['生成方式',c<=9?'枚举':'节点 MIQP'],['新线额外费用',(Math.log(unions(c))/2).toFixed(3)+' H']]);
}
$('#width').oninput=priceView;$$('[data-c]').forEach(b=>b.onclick=()=>{$('#width').value=b.dataset.c;priceView()});priceView();

const rounds=[
 ['重评分','根据已有观测拟合竞争树','第 h 小时开始时，data 只含 120 + h 行。用相同叶集拟合每棵树，按分差决定保留当前工作树还是换树。','[[probe_cert:426-438]]'],
 ['定问题','找出尚未分开的竞争树','根据上一小时的分差变化与预测更新反馈系数。开放问题对应的 delta 字典存的是距离目标还差多少，日志 open 存的则是当前分差。','[[probe_cert:438-450]]'],
 ['取报价','先看设备能提供哪些档位','参与者用历史预测和设备当前状态确定报价。world.menu(h) 输出按电表分组的 (带符号功率 pu, 金额) 列表。没有开放问题或预算不足时跳过采购。','[[probe_cert:451-458]] [[households:406-434]]'],
 ['选订单','以预测分离收益扣除费用','运营方过滤报价，比较短名单和全菜单求解的候选。订单 u 是长度 n 的向量，正数增加用电，负数降低用电。预期净收益不为正时返回 None。','[[probe_cert:297-319]] [[probe_order_exact:129-137]]'],
 ['执行','逐个 15 分钟点模拟','设备在真实模拟负荷下执行订单并更新状态。返回 dp、dq 两个 4 × n 的功率偏差数组和 delivery 记录。结算只支付实际交付的合格部分。','[[households:446-501]] [[households:615-667]]'],
 ['追加读数','把执行结果写回观测窗口','先扣减承诺金额并保留本小时日志。调用 sim.hours(first_hour+h, 1, dp, dq)，再对六个字段执行 join。数据增加一行，下小时重新评分。','[[probe_cert:471-481]] [[node_study:234-235]]']
];
$('#cycle').innerHTML=rounds.map((r,i)=>'<button data-phase="'+i+'"><small>'+pad(i+1)+'</small>'+r[0]+'</button>').join('');
function phase(i){
  const x=rounds[i];
  $$('[data-phase]').forEach((b,j)=>setPressed(b,i===j));
  $('#cycleBody').innerHTML=refs('<h3>'+x[1]+'</h3><p>'+x[2]+'</p>'+x[3]);
}
$$('[data-phase]').forEach(b=>b.onclick=()=>phase(+b.dataset.phase));phase(0);
function gapView(){
  const g=+$('#gap').value,target=4.6+($('#place').checked?Math.log(50):0);
  $('#gTxt').textContent=g.toFixed(1);
  const result=g < -4.6?'切换工作树，重建问题池。':g>=target?'本小时已达到目标，不再为这个问题采购。':'保持工作树，问题开放。剩余差距 δ = '+(target-g).toFixed(3)+'，采购权重 w = '+(2/(1+Math.exp(g/2))).toFixed(3)+'。';
  $('#decision').textContent='目标 '+target.toFixed(3)+'　'+result;
}
$('#gap').oninput=$('#place').onchange=gapView;
$$('[data-gap]').forEach(b=>b.onclick=()=>{$('#gap').value=b.dataset.gap;gapView()});gapView();
function dualView(){
  const g=+$('#dual').value,l=g < -1e-9;
  $('#lScore').textContent='H_L = '+(100+g).toFixed(1);$('#dualTxt').textContent=g.toFixed(1);
  $('#nPath').classList.toggle('won',!l);$('#lPath').classList.toggle('won',l);
  $('#winner').textContent=l?'选择 L。H 降低 '+(-g).toFixed(1)+'，日终比选无需达到 4.6。':g===0?'选择 N。两条路径同分时保留重新建树的一路。':'选择 N。重新建树一路的 H 更小。';
}
$('#dual').oninput=dualView;$$('[data-dual]').forEach(b=>b.onclick=()=>{$('#dual').value=b.dataset.dual;dualView()});dualView();
function billView(){
  const kw=+$('#lastKw').value,delivered=(6+kw)/4;
  $('#kwTxt').textContent=kw.toFixed(1)+' kW';
  $('#bill').innerHTML='<dl class="dict">'+
    '<dt>offers[7]</dt><dd>最大档 <code>(0.01, 2.40)</code>。功率 2 / 200 = 0.01 pu，1 小时承诺额为 2.40 元。</dd>'+
    '<dt>hourly[h].order</dt><dd><code>{7: 2.0}</code>。小时日志转回 kW，向设备发出的目标保持不变。</dd>'+
    '<dt>delivered[7]</dt><dd><code>[2.0, 2.0, 2.0, '+kw.toFixed(1)+']</code> kW。每个数都是相对本小时不下单情形的净功率差。</dd>'+
    '<dt>kwh_delivered</dt><dd>0.25 × (6 + '+kw.toFixed(1)+') = <b>'+delivered.toFixed(3)+' kWh</b></dd>'+
    '<dt>delivery.settled</dt><dd>'+delivered.toFixed(3)+' × 1.2 = <b>'+(delivered*1.2).toFixed(2)+' 元</b>，比承诺金额少 '+((2-delivered)*1.2).toFixed(2)+' 元。</dd></dl>';
}
$('#lastKw').oninput=billView;billView();
const recordData={
  disk:[
    ['row.alg1','默认 --probe 的 6 + 0 对照。含 tree、lines、first、passes、stop、score 和 accuracy 等。--only-ladder 跳过该字段。[[run_case:32-43]]'],
    ['row.ladder.start','起点的 tree、certified、wrong、false_certified、load、solver、seconds 和 accuracy。未计量叶启用时，这里的 tree 可含编号 n。[[run_case:80-89]]'],
    ['row.ladder.end','在起点同类字段之外，cost 是承诺金额，settled 是实付金额，hours 是实际下单的小时数。此处没有 hourly。[[run_case:69-75]]'],
    ['row.ladder.end.dual','path、H、H_N、H_L、identical、shared、seconds。详细起点、逐轮记录和各自的停止原因没有写入。[[run_case:71-75]]'],
    ['row.ladder.end.solver','topology_tree、topology_node、certificate_tree、certificate_node 各含 n、proved、stopped、gaps_h、gap_at_least_m。日终统计从 DUAL 开始。[[alg1:133-146]]'],
    ['row.ladder.end.accuracy','包含 n、mast_kept、mast、right、behind、found、extra、certified_wrong 等评价值，需要真实拓扑。[[cases:53-71]]'],
    ['row.ladder.switches / settings','记录预算、响应截断、问题权重和资源版本等。row.seconds 从算例建好后起计，若含对照则一起计时，排除最终写文件。[[run_case:53-77]]']
  ],
  ram:[
    ['rung = alg2.ladder(f, 1)','返回 start、days、switches、hours、pf、settings、seconds。k 限定为 1。days 长度为 1，包含逐时记录和 DUAL 两路的细节。[[alg2:195-219]]'],
    ['d = rung["days"][0]','带有 targets、dual、hourly、solver、kwh、kwh_delivered、rivals 等字段。原始六个观测数组由 alg2.day 返回给 ladder，未包含在最终 rung 中。[[alg2:137-166]]'],
    ['d["hourly"][h]','24 个日志条目。hour 从 0 计，open 存分差，need 存目标，kappa 存反馈系数，order 是 kW 字典，cost 是承诺金额。走采购分支才有 solver。[[probe_cert:447-477]]'],
    ['d["hourly"][h]["delivery"]','主算例中的交付日志。settled 为实付金额，at_limit 统计设备触限，kwh_delivered 是结算口径的交付电量。合成 Flat 算例可能没有该字段。[[households:481-501]]'],
    ['d["targets"]','questions 是初始竞争数，asks 为重建次数，lead_tree 为最后的工作树，end 只列分差小于两倍 m 的其他树。[[probe_cert:478-486]]'],
    ['d["dual"]','N0 和 L0 为两路起点。passes 与 stop 各按 N、L 分组。最终树在 d["tree"]，dual 本身也保留所选树。[[alg2:119-134]]']
  ]
};
function recordView(k){
  $$('[data-store]').forEach(b=>setPressed(b,k===b.dataset.store));
  $('#recordRows').innerHTML=recordData[k].map(([key,explain],i)=>'<details '+(i===2?'open':'')+'><summary>'+esc(key)+'</summary><p>'+refs(explain)+'</p></details>').join('');
}
$$('[data-store]').forEach(b=>b.onclick=()=>recordView(b.dataset.store));recordView('disk');
const commands=[
  ['只检查小网络的调用是否接通','alg2_smoke.py out.json','12 块表、2 个被动日和 1 个探测日。合成数据走 Flat 分支，仍需求解许可。可加 --load 测未计量负荷。[[alg2_smoke:12-47]]'],
  ['纯被动辨识','run_case.py --layout A1 --draw 0 --seed 81 --days 6','6 + 0。去掉 --days 6 时默认 8 + 0。'],
  ['只求 5 + 1 的起点','run_case.py --layout A1 --draw 0 --seed 81 --start','返回 row.start，停在主动探测之前。'],
  ['比较主动探测与纯被动','run_case.py --layout M2p --draw 0 --seed 81 --probe','默认同一算例下输出 alg1 与 ladder。默认文件名由 case 名和 _probe5p1.json 拼成，--only-ladder 不会改变这个名字，保留不同结果时用 --out 分开。[[run_case:137-165]]'],
  ['查看批量运行入口','run_all.py --seeds 81 --workers 1 --probe','默认 8 种布局各 2 次抽样，资源消耗较大。逐案追加到 results/ 下的 JSONL，先核对错误行再看表。[[run_all:91-147]]']
];
$('#commands').innerHTML=commands.map(([name,cmd,note],i)=>'<h3>'+name+'</h3><div class="cmd"><span class="prompt">$</span><code id="cmd'+i+'">python '+cmd+'</code><button class="copy" data-copy="cmd'+i+'" aria-label="复制命令">'+icon('copy')+'</button></div><p class="fine">'+refs(note)+'</p>').join('');
const source=$('#source'),snippet=$('#snippet'),search=$('#search');
let clip='',openedFile='';
// Colour tokens only after escaping the text. The embedded snapshot is never evaluated.
function paint(line){
  const rx=/(#.*$|"(?:[^"\\]|\\.)*"|'(?:[^'\\]|\\.)*'|\b(?:def|class|from|import|return|for|while|yield|try|except|finally|if|else|elif|and|or|not|in|is|with|as|True|False|None|continue|break|raise|assert|lambda)\b)/g;
  return line.split(rx).map((part,i)=>{
    if(i%2===0)return esc(part);
    const tag=part.startsWith('#')?'em':/^["']/.test(part)?'u':'b';
    return '<'+tag+'>'+esc(part)+'</'+tag+'>';
  }).join('');
}
function viewFile(path,a,b){
  if(search.open)search.close();
  const data=src[path],lo=Number(a)||1,hi=Number(b)||data.length;
  if(!data||lo<1||lo>hi||hi>data.length)throw Error('Source range out of bounds: '+path);
  openedFile=path;
  $('#filename').textContent=path;
  $('#lines').textContent='L'+lo+'–'+hi;
  $('#remote').href=github+rev+'/topology_study/standalone/'+path+'#L'+lo+'-L'+hi;
  clip=data.slice(lo-1,hi).join('\n');
  $('#symbols').innerHTML='<option value="">跳至定义 · '+data.length+' 行</option><option value="1,'+data.length+'">查看全文件</option>'+symbols.filter(s=>s[1]===path).map(s=>'<option value="'+s[2]+','+s[3]+'">'+s[2]+'　'+esc(s[0])+'</option>').join('');
  snippet.innerHTML=data.map((s,i)=>'<div class="srcLine '+(i>=lo-1 && i<hi && (lo>1||hi<data.length)?'lit':'')+'"><i>'+(i+1)+'</i><span>'+paint(s)+'</span></div>').join('');
  if(!source.open) source.showModal();
  snippet.scrollLeft=0;
  snippet.scrollTop=snippet.children[lo-1].offsetTop-snippet.children[0].offsetTop-49;
}
$('#symbols').onchange=e=>{if(e.target.value)viewFile(openedFile,...e.target.value.split(','))};
$('#wrap').onclick=e=>{const b=e.currentTarget;const target=snippet.querySelector('.lit');b.setAttribute('aria-pressed',snippet.classList.toggle('wrap'));if(target)snippet.scrollTop=target.offsetTop-snippet.children[0].offsetTop-49};
if(matchMedia('(max-width:680px)').matches)$('#wrap').click();
$$('dialog').forEach(d=>{
  d.querySelector('.close').onclick=()=>d.close();
  d.onclick=e=>{if(e.target===d){const r=d.getBoundingClientRect();if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)d.close()}};
});
async function copy(text,el){
  let ok=false;
  try{await navigator.clipboard.writeText(text);ok=true}catch{
    const t=document.createElement('textarea');t.value=text;t.style='position:fixed;opacity:0;';
    (source.open?source:document.body).append(t);t.select();
    try{ok=document.execCommand('copy')}catch{}t.remove();
  }
  const old=el.innerHTML;
  el.innerHTML=ok?'已复制':'手动复制';
  setTimeout(()=>el.innerHTML=old,1600);
}
$('#copyLines').onclick=e=>copy(clip,e.currentTarget);
document.addEventListener('click',e=>{
  const f=e.target.closest('[data-file]'),c=e.target.closest('[data-copy]');
  if(f)viewFile(f.dataset.file,f.dataset.a,f.dataset.b);
  if(c)copy(document.getElementById(c.dataset.copy).textContent,c);
});
const query=$('#query'),matches=$('#matches');
const searchable=p=>[...p.querySelectorAll('h1,h2,h3,p,dd,td,summary')];
let cursor=0;
function find(){
  const q=query.value.trim().toLowerCase(),has=s=>s.toLowerCase().includes(q);
  let html='';
  const entry=(label,desc,attrs)=>'<button class="hit" '+attrs+'><span>'+esc(label)+'</span><small>'+esc(desc)+'</small></button>';
  const index=sections.map(p=>[p.id,p.dataset.title,searchable(p).map(n=>n.textContent)]);
  const topic=index.filter(([,title,lines])=>has(title)||lines.some(has)).map(([id,title,lines])=>{
    const s=lines.find(has)||lines[0],i=s.toLowerCase().indexOf(q);
    return entry(title,s.slice(Math.max(0,i-14)),'data-page="'+id+'" data-index="'+(q&&!has(title)?lines.indexOf(s):-1)+'"');
  });
  if(topic.length)html+='<h4>讲解章节</h4>'+topic.join('');
  if(q){
    const fs=Object.keys(src).filter(has);
    if(fs.length)html+='<h4>文件</h4>'+fs.map(f=>entry(f,roles[basefile(f).slice(0,-3)],'data-file="'+f+'"')).join('');
    const fn=symbols.filter(s=>has(s[0])).sort((a,b)=>a[0].length-b[0].length);
    if(fn.length)html+='<h4>函数、类与方法</h4>'+fn.slice(0,36).map(s=>entry(s[0],s[1]+'　L'+s[2]+'–'+s[3],'data-file="'+s[1]+'" data-a="'+s[2]+'" data-b="'+s[3]+'"')).join('');
    let hits=[];
    for(const [file,lines] of Object.entries(src)){
      lines.forEach((s,i)=>{if(has(s))hits.push([file,i+1,s.trim()])});
    }
    if(hits.length){
      hits.sort((a,b)=>Number(a[2].startsWith('#'))-Number(b[2].startsWith('#')));
      html+='<h4>源码行 · '+hits.length+' 处'+(hits.length>100?'，显示前 100 处':'')+'</h4>'+hits.slice(0,100).map(([file,k,s])=>entry(basefile(file)+' · L'+k,s,'data-file="'+file+'" data-a="'+k+'" data-b="'+k+'"')).join('');
    }
  }
  matches.innerHTML=html||'<p>未找到相关内容。可尝试 probe_day、settled 或“柜线”。</p>';
  cursor=0;matches.scrollTop=0;
  matches.querySelector('.hit')?.classList.add('sel');
}
query.oninput=find;
function openSearch(){if(source.open)source.close();mobileMenu(false);if(!search.open)search.showModal();query.value='';find();query.focus()}
$('#find').onclick=openSearch;
matches.onclick=e=>{
  const b=e.target.closest('[data-page]');
  if(b){
    search.close();
    const page=document.getElementById(b.dataset.page);
    const sel=searchable(page)[+b.dataset.index];
    history.pushState(null,'','#'+b.dataset.page);
    go();
    if(sel){
      const detail=sel.closest('details');
      if(detail)detail.open=true;
      sel.classList.add('located');
      sel.scrollIntoView({block:'center'});
      setTimeout(()=>sel.classList.remove('located'),2500);
    }
  }
};
document.addEventListener('keydown',e=>{
  if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='k'){e.preventDefault();openSearch();return}
  if(e.key==='Escape')mobileMenu(false);
  if(!search.open||document.activeElement!==query)return;
  const hits=$$('#matches .hit');
  if(!hits.length)return;
  if(e.key==='Enter'){e.preventDefault();hits[cursor].click();return}
  if(e.key==='ArrowDown'||e.key==='ArrowUp'){
    e.preventDefault();hits[cursor].classList.remove('sel');
    cursor=(cursor+(e.key==='ArrowDown'?1:-1)+hits.length)%hits.length;
    hits[cursor].classList.add('sel');hits[cursor].scrollIntoView({block:'nearest'});
  }
});
go();
