// Run against the local HTML without using the network or a running research project.
const { chromium } = require('playwright');
const assert = require('node:assert/strict');
const { pathToFileURL } = require('node:url');
const path = require('node:path');

async function check(browser) {
  const page = await browser.newPage({ viewport: { width: 1440, height: 970 }, offline: true });
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  page.setDefaultTimeout(4000);
  await page.goto(pathToFileURL(process.argv[2] || path.join(__dirname, 'index.html')).href);
  const click = selector => page.locator(selector).first().click();
  const read = () => page.locator('#snippet .sel').innerText();
  assert.match(await read(), /world.deliver/);
  await click('.pick .seg button:last-child');
  assert.match(await read(), /def deliver/);
  await click('#routes button:nth-child(2)');
  await click('#tabs button:nth-child(2)');
  assert.match(await read(), /def deliver/);
  await click('#tabs button:nth-child(4)');
  for (const call of ['hours', 'join']) {
    await click('.record[data-key=' + call + ']');
    assert.match(await read(), /sim.hours/);
    await click('.pick .seg button:last-child');
    assert((await read()).includes('def ' + call + '('));
  }
  await click('#tabs button:first-child');
  await click('#checks');
  assert.match(await page.locator('dialog').innerText(), /WGT/);
  await click('#showTrace');
  for(const which of [1,2]){
    await click('.traceChoice:first-of-type button:nth-child('+which+')');
    for(const h of [1,2,3]){
      await click('.traceChoice:nth-of-type(2) button:nth-child('+h+')');
      assert.match(await page.locator('.traceGrid').innerText(),new RegExp((119+h)+' → '+(120+h)));
    }
  }
  await page.keyboard.press('Escape');
  await click('#checks');
  await click('dialog .jump');
  assert.match(await page.locator('#all .sel').innerText(), /budget=alg2.BUDGET/);
  await page.keyboard.press('Escape');
  await page.locator('[data-key=deliver]').dblclick();
  assert.match(await page.locator('#all .sel').innerText(), /world.deliver/);
  await page.keyboard.press('Escape');
  await click('#compare');
  assert.match(await page.locator('dialog').innerText(), /6,912/);
  await page.keyboard.press('Escape');
  await page.keyboard.press('/');
  await page.locator('#q').fill('477');
  assert.equal(await page.locator('#hits button').count(), 2);
  await click('#hits button:last-child');
  assert.equal(await page.evaluate(() => key), 'join');
  await click('#tabs button:nth-child(2)');
  await click('.stages button:nth-child(3)');
  await page.locator('#exit').selectOption({index:1});
  assert.match(await read(), /"empty"/);
  await page.locator('#exit').selectOption({index:2});
  assert.match(await read(), /"inf"/);
  const checked = await page.evaluate(() => {
    const seen = new Set();
    for (const n of [0, 1, 2]) {
      scenario(n);
      for (const e of (n===1 ? [0, 1, 2] : [0])) {
        exit=e;
        const active=route();
        if (active.includes('remember')!==(n!==0) || active.includes('commit')!==(n===2) ||
            active.includes('skip')!==(n===0) || !active.includes('join')) throw Error('branches');
        for(const k of active) {
          if(seen.has(k)) continue;
          pick(k,false);
          const m=M[k], l=locationOf(m);
          if (!document.querySelector('.arrow[aria-pressed=true]') ||
              Number(document.querySelector('#snippet .sel').dataset.line)!==l.line ||
              D.src[l.filePath][l.line-1]!==l.expectedLineText) throw Error(k);
          if (m.defLocation) {
            side=1;detail();
            if (document.querySelector('#snippet .sel .src').textContent!==m.defLocation.expectedLineText) throw Error('def '+k);
          }
          seen.add(k);
        }
      }
    }
    setTab(3);
    for(let i=0;i<document.querySelectorAll('#body .record').length;i++) {
      const x=document.querySelectorAll('#body .record')[i];
      x.click();
      if (x.dataset.key!==key)throw Error('bookmark '+key);
    }
    setTab(1);
    pick('join_ret',false);
    step(1);
    if(key!=='rescore'||h!==23)throw Error('phase boundary');
    setTab(0);
    for(let i=0;i<24;i++){
      time(i);
      if(!document.getElementById('counter').textContent.includes((120+i)+' → '+(121+i)))throw Error('time');
      if(!fieldsView().includes((121+i)+' × 74'))throw Error('shape');
    }
    setTab(2);
    if(!document.querySelector('.dims').textContent.includes('144 × 74'))throw Error('last hour');
    setTab(0);
    return [seen.size,D.steps.length];
  });
  assert.deepEqual(checked,[86,86]);
  const guide=await page.evaluate(()=>{
    let count=0;
    for(const [id,nodes] of Object.entries(D.guide)){
      for(const [i,node] of nodes.entries()){
        chapter(id,i);
        if($('walkCode').querySelector('.sel .src').textContent!==node.expectedLineText)
          throw Error('chapter anchor '+node.name);
        count++;
      }
    }
    chapter('hour');
    return count;
  });
  assert.equal(guide,20);
  await click('[data-part=entry]');
  await page.keyboard.press('ArrowRight');
  assert.match(await page.locator('#walkCode .sel').innerText(), /runtime_fingerprint/);
  await click('[data-part=passive]');
  await click('.readNode .file button');
  assert.match(await page.locator('#all .sel').innerText(), /node_probe2.refit/);
  await page.keyboard.press('Escape');
  await click('[data-part=hour]');
  for(const width of [1440, 1100, 900, 768, 390, 350]){
    await page.setViewportSize({width,height:844});
    await page.reload();
    const overflow=await page.evaluate(()=>{
      const bad=[];
      for(let i=0;i<4;i++) {
        setTab(i);
        if (document.documentElement.scrollWidth>innerWidth+1)bad.push(i);
      }
      setTab(0);
      for(const id of Object.keys(D.guide)){
        chapter(id,0,false);
        if(document.documentElement.scrollWidth>innerWidth+1)bad.push(id);
      }
      chapter('hour',0,false);
      return bad;
    });
    assert.deepEqual(overflow,[],width+'px');
    if(width===390){
      await click('[data-key=deliver]');
      await click('.pick .seg button:last-child');
      assert.match(await read(), /def deliver/);
      await click('.mobile');
    }
  }
  assert.deepEqual(errors,[]);
  console.log('OK: 86 messages, 20 guide steps, 6 compared hours, 3 paths, 3 solver exits, 24 hours, 4 chapters, 4 views, 6 widths.');
}

(async()=>{
  const browser=await chromium.launch({executablePath:process.env.CHROME_BIN});
  try { await check(browser); } finally { await browser.close(); }
})().catch(e=>{ console.error(e); process.exitCode=1; });
