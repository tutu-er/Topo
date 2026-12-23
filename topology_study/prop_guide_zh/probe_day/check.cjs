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
    if(key!=='rescore')throw Error('phase boundary');
    setTab(0);
    for(let i=0;i<24;i++){
      time(i);
      if(!document.getElementById('counter').textContent.includes((120+i)+' → '+(121+i)))throw Error('time');
    }
    return [seen.size,D.steps.length];
  });
  assert.deepEqual(checked,[84,84]);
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
  console.log('OK: 84 messages, 3 paths, 3 solver exits, 24 hours, 4 views, 6 widths.');
}

(async()=>{
  const browser=await chromium.launch({executablePath:process.env.CHROME_BIN});
  try { await check(browser); } finally { await browser.close(); }
})().catch(e=>{ console.error(e); process.exitCode=1; });
