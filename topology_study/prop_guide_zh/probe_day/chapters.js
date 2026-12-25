"use strict";
const guideMap={
 entry:['输入与入口','哪些数据进入一次运行？','先选案例和比较方式，再把负荷、光伏与网络布局变成观测数组。','python run_case.py --layout M2p --seed 81 --draw 1 --probe','52 / 74','A1_0 与 M2p_1 的电表数'],
 passive:['被动辨识','前五天怎样得到起始树？','沿着实际入口进入辨识器，查看候选线路、重选与停止条件。','120 小时量测   →   线路池   →   局部改进   →   起始树','9 → 3','九种构造，至少三票入池'],
 hour:['逐时探测'],
 result:['日终与输出','最后选了哪棵树，保存了什么？','从两个起点出发，用同一模型比较结果，再区分求解、认证和真值评价。','days[0]   →   ladder.end   →   results/*.json','24 / 0–24','逐时记录数 / 成交小时数']
};
let pageId='hour',pageIndex=0;
function chapter(id,i=0,update=true){
 if(!Object.hasOwn(guideMap,id))id='hour';
 pageId=id;pageIndex=i;hideDetail();
 if(update&&location.hash!=='#'+id){try{history.pushState(null,'','#'+id)}catch{location.hash=id}}
 $('chapters').innerHTML=Object.entries(guideMap).map(([k,a],j)=>
   `<button aria-pressed="${k===id}" data-part="${k}" onclick="chapter('${k}')"><b>${pad(j+1)}</b>${a[0]}</button>`).join('');
 $('walk').hidden=id==='hour';$('hourView').hidden=id!=='hour';
 if(id==='hour'){render();return}
 const [title,heading,lead,trail,metric,legend]=guideMap[id],list=D.guide[id],item=list[i];
 const f=item.filePath,n=item.line;
 const next=Object.keys(guideMap)[Object.keys(guideMap).indexOf(id)+1];
 $('walk').innerHTML=`
 <section class="heading between">
   <div><div class="over">STANDALONE &nbsp; / &nbsp; ${title}</div><h1>${heading}</h1><p>${lead}</p></div>
   <div class="stat"><strong>${metric}</strong> ${legend}</div>
 </section>
 <div class="trail"><code>${trail}</code></div>
 <div class="grid">
  <section class="board trailList">
   <div class="between lead"><h2>沿代码阅读</h2><small>← → &nbsp; 切换步骤</small></div>
   ${list.map((m,j)=>`<button class="walkNode" data-index="${j}" aria-pressed="${i===j}" onclick="chooseNode(${j})">
     <b>${pad(j+1)}</b><span><strong>${esc(m.name)}</strong><small>${esc(m.transfer)}</small></span>
     <code>${esc(name(m.filePath))}</code>
    </button>`).join('')}
    <div class="between meta"><span></span>${next?`<button class="outline" onclick="chapter('${next}')">下一章 · ${guideMap[next][0]} →</button>`:'<button class="outline" onclick="checks()">查看修复与核验 ↗</button>'}</div>
  </section>
  <section class="board readNode">
   <div class="lead"><div class="between"><div class="over">${title} &nbsp; / &nbsp; ${pad(i+1)} · ${pad(list.length)}</div>
    <div class="arrows"><button onclick="moveGuide(-1)" ${i===0?'disabled':''} aria-label="上一步">←</button><button onclick="moveGuide(1)" ${i===list.length-1?'disabled':''} aria-label="下一步">→</button></div></div>
    <h2>${esc(item.name)}</h2><p>${esc(item.body)}</p></div>
   <div class="editor"><div class="file between"><code>${esc(f)} · L${n}</code><button onclick="source('${f}',${n})">完整文件 ↗</button></div><div id="walkCode" class="code">${code(item)}</div></div>
   <div class="meta between"><code>${esc(scope(f,n))}()</code><small>固定版本 · ${D.revision.slice(0,8)}</small></div>
  </section>
 </div>`;
 center($('walkCode'),$('walkCode').querySelector('.sel'));
}
function chooseNode(i){
 chapter(pageId,i,false);
 if(mobile.matches)document.querySelector('.readNode').scrollIntoView({block:'nearest'});
}
function moveGuide(j){
 if(pageId==='hour'){step(j);return}
 let i=pageIndex+j;
 if(i>=0&&i<D.guide[pageId].length)chooseNode(i);
}
