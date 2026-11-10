const { chromium } = require('/opt/node22/lib/node_modules/playwright');
const fs = require('fs');
(async () => {
  const browser = await chromium.launch({ executablePath: '/opt/pw-browsers/chromium' });
  const ctx = await browser.newContext({ userAgent: 'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/141.0 Safari/537.36' });
  const page = await ctx.newPage();
  const q = process.argv[2], out = process.argv[3];
  page.on('response', async r => {
    const u = r.url();
    if (u.includes('/search/ajax/project')) {
      console.log('RESP', r.status(), u.slice(0, 160));
      try { const b = await r.text(); fs.appendFileSync(out, b + '\n'); } catch (e) {}
    }
  });
  await page.goto('https://db.cngb.org/search/project/?q=' + encodeURIComponent(q), { waitUntil: 'networkidle', timeout: 120000 }).catch(e => console.log('goto', e.message));
  console.log('URL', page.url());
  await page.waitForTimeout(20000);
  await browser.close();
})();
