const { chromium } = require('/opt/node22/lib/node_modules/playwright');
(async () => {
  const qs = process.argv.slice(2);
  const browser = await chromium.launch({ executablePath: '/opt/pw-browsers/chromium' });
  const page = await browser.newPage();
  for (const q of qs) {
    try {
      await page.goto('https://db.cngb.org/search/?q=' + encodeURIComponent(q), { waitUntil: 'networkidle', timeout: 90000 });
      await page.waitForTimeout(5000);
      const t = await page.evaluate(() => document.body ? document.body.innerText : '');
      console.log('=====', q, '\n' + t.replace(/\n\s*\n+/g, '\n').slice(0, 3500));
    } catch (e) { console.log('=====', q, 'ERR', e.message); }
  }
  await browser.close();
})();
