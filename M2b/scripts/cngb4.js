const { chromium } = require('/opt/node22/lib/node_modules/playwright');
const fs = require('fs');
(async () => {
  const browser = await chromium.launch({ executablePath: '/opt/pw-browsers/chromium' });
  const page = await (await browser.newContext()).newPage();
  const out = 'cg_proj.txt';
  page.on('response', async r => {
    const u = r.url();
    if (/ajax|api\/search|search\/project/.test(u) && !/\.(js|css)/.test(u)) {
      console.log('RESP', r.status(), u.slice(0, 200));
      try { fs.appendFileSync(out, (await r.text()).slice(0, 200000) + '\n=====\n'); } catch (e) {}
    }
  });
  await page.goto('https://db.cngb.org/data_resources/project', { waitUntil: 'networkidle', timeout: 120000 });
  const inp = await page.$('input[type=text], input[type=search], input:not([type])');
  console.log('input?', !!inp);
  if (inp) { await inp.fill(process.argv[2]); await inp.press('Enter'); }
  await page.waitForTimeout(25000);
  console.log('URL', page.url());
  const t = await page.evaluate(() => document.body.innerText);
  const m = t.match(/(CNP\d{7}|PRJ[A-Z]{2}\d+)/g) || [];
  console.log('IDs on page', [...new Set(m)].slice(0, 60).join(' '));
  await browser.close();
})();
