const {chromium}=require('playwright');
const {resolve}=require('node:path');
const {pathToFileURL}=require('node:url');
const assert=require('node:assert/strict');
(async()=>{
  const browser=await chromium.launch({headless:true,executablePath:process.env.CHROME_BIN || undefined,args:['--disable-background-networking','--disable-sync','--disable-extensions']});
  try{
    const errors=[];
    const page=await browser.newPage({viewport:{width:1440,height:960},offline:true});
    page.on('pageerror',e=>{console.log('browser error',e);errors.push(e.message)});
    page.on('request',r=>{if(!r.url().startsWith("file:"))errors.push('non-local '+r.url())});
    page.setDefaultTimeout(5000);
    const url=pathToFileURL(resolve(process.argv[2] || __dirname+'/index.html')).href;
    await page.goto(url);
    const text=s=>page.locator(s).innerText(), click=s=>page.locator(s).first().click();
    const goto=async name=>{await page.goto(url+'#'+name);await page.locator('#'+name+'.active').waitFor()};
    console.log('first screen',await text('h1:visible'));
    await click('[data-mode=plain]'); assert.ok(!(await text('#cmd')).includes('--probe'));
    await click('[data-mode=start]');assert.ok((await text('#cmd')).includes('--start'));
    await click('[data-mode=probe]');assert.ok((await text('#cmd')).includes('--probe'));
    for(let i=0;i<5;i++)await click('[data-step="'+i+'"]');
    await click('#stepBody .ref');
    assert.ok((await text('#filename')).includes('alg2'));
    await page.selectOption('#symbols',{label:'169　start'});
    assert.equal(await text('#lines'),'L169–192');
    await page.keyboard.press('Escape');
    await page.keyboard.press('Control+k');
    await page.fill('#query','order_miqp');
    await click('#matches [data-file]');
    assert.ok((await text('#filename')).includes('probe_order_exact.py'));
    await page.keyboard.press('Escape');
    await click('#find');await page.fill('#query','柜线');await click('#matches [data-page]');
    await goto('map');assert.equal(await page.locator('button.file').count(),35);
    await goto('data');
    await click('#hiddenLeaf');await page.locator('#hours').fill('24');assert.match(await text('#shape'),/144 × 75/);
    await goto('tree');
    await click('[data-set="1,2"]');assert.match(await text('#compat'),/重叠/);
    for(let n=0;n<64;n++){
      const ok=await page.evaluate(n=>{
        document.querySelectorAll('[data-leaf]').forEach((b,i)=>{if((b.getAttribute('aria-pressed')==='true')!==!!(n&(1<<i)))b.click()});
        return document.getElementById('compat').textContent.includes('可以加入');
      },n);
      const size=n.toString(2).replaceAll('0','').length;
      assert.equal(ok,size>1&&size<6&&n!==3&&n!==12&&![3,12].some(g=>(g&n)!==0&&(g&n)!==g),n+' '+await text('#compat'));
    }
    await goto('identify');await click('[data-c="10"]');assert.match(await text('#counts'),/1,012/);
    await goto('probe');for(let j=0;j<6;j++)await click('[data-phase="'+j+'"]');
    await click('[data-gap="-4.6"]');assert.match(await text('#decision'),/保持/);
    await click('[data-gap="-4.7"]');assert.match(await text('#decision'),/切换/);
    await click('[data-gap="4.6"]');assert.match(await text('#decision'),/达到目标/);
    await click('#place');assert.match(await text('#decision'),/保持/);
    await goto('results');
    await page.locator('#lastKw').fill('1.2');assert.match(await text('#bill'),/2.16 元/);
    await page.locator('#lastKw').fill('0');assert.match(await text('#bill'),/1.80 元/);
    await click('[data-dual="0"]');assert.match(await text('#winner'),/选择 N/);
    await click('[data-dual="-0.1"]');assert.match(await text('#winner'),/选择 L/);
    await click('[data-store=ram]');assert.match(await text('#recordRows'),/hourly/);await click('[data-store=disk]');
    await goto('audit');
    const ids=await page.locator('section').evaluateAll(xs=>xs.map(x=>x.id));
    for(const w of [1440,1024,768,390,320]){
      await page.setViewportSize({width:w,height:850});
      for(const id of ids){
        await goto(id);
        const y=await page.locator('section.active h1').evaluate(e=>e.getBoundingClientRect().top);if(y<56)errors.push({w,id,y});
        const o=await page.evaluate(()=>({
          width:document.documentElement.scrollWidth,
          missing:[...document.querySelectorAll('section.active')].filter(s=>s.innerText.includes('[[')||s.innerText.includes('undefined')).length,
          over:[...document.querySelectorAll('.active .board,.active .file,.active .cmd,.active .codebox')].filter(n=>n.scrollWidth>n.clientWidth+2).map(n=>n.id||n.className)
        }));
        if(o.width>w+2||o.missing||o.over.length)errors.push({w,id,o});
      }
    }
    await click('.menuButton');await click('nav a[href="#home"]');await page.locator('#home.active').waitFor();
    await click('#stepBody .ref');await click('#wrap');await click('#source .close');
    // Exercise each static deep link and compare the highlighted source to the requested slice.
    const count=await page.evaluate(()=>{
      let n=0;const src=JSON.parse(document.querySelector('#snapshot').textContent).src;
      for(const b of document.querySelectorAll('main [data-file]')){
        const path=b.dataset.file,k=b.dataset.a||1;if(!src[path]||+k<1||+(b.dataset.b||1)>src[path].length)throw Error('reference '+path);
        if(b.dataset.a){
          b.click();
          const lines=[...document.querySelectorAll('#snippet .lit>span')].map(el=>el.textContent);
          if(lines.join('\n')!==src[path].slice(+k-1,+b.dataset.b).join('\n'))throw Error('source mismatch '+path+':'+k);
          document.getElementById('source').close();
        }
        n++;
      }
      return n;
    });
    console.log('pages',ids.length,'references and files in DOM',count,'35 files, 64 tree subsets, 5 viewport widths, both switch thresholds, search, routes and dialogs',JSON.stringify(errors));
    assert.equal(errors.length,0);
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
