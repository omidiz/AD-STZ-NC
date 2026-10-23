const { chromium } = require('/opt/node22/lib/node_modules/playwright');
(async () => {
  const browser = await chromium.launch({ executablePath: '/opt/pw-browsers/chromium' });
  const page = await browser.newPage();
  const api = [];
  page.on('response', async r => { const u = r.url(); if (/search|api/i.test(u) && !/\.(js|css|png|svg|woff)/.test(u)) { api.push(r.status() + ' ' + u); } });
  for (const q of process.argv.slice(2)) {
    await page.goto('https://db.cngb.org/search/project/?q=' + encodeURIComponent(q), { waitUntil: 'networkidle', timeout: 120000 }).catch(e => console.log('goto', e.message));
    await page.waitForTimeout(15000);
    const t = await page.evaluate(() => document.body ? document.body.innerText : '');
    const m = t.match(/(CNP\d+|PRJ[A-Z]+\d+)[\s\S]{0,200}/g) || [];
    console.log('=====', q, 'matches', m.length);
    m.slice(0, 40).forEach(x => console.log('  ', x.replace(/\s+/g, ' ').slice(0, 180)));
    const idx = t.indexOf('result'); if (m.length === 0) console.log(t.replace(/\n\s*\n+/g, '\n').slice(0, 800));
  }
  console.log('API', [...new Set(api)].slice(0, 20));
  await browser.close();
})();
