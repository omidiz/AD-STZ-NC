const { chromium } = require('/opt/node22/lib/node_modules/playwright');
(async () => {
  const ids = process.argv.slice(2);
  const browser = await chromium.launch({ executablePath: '/opt/pw-browsers/chromium' });
  const page = await browser.newPage({ userAgent: 'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/141.0 Safari/537.36' });
  for (const id of ids) {
    try {
      await page.goto('https://ngdc.cncb.ac.cn/gsa/browse/' + id, { waitUntil: 'domcontentloaded', timeout: 60000 });
      await page.waitForTimeout(8000);
      await page.waitForSelector('body', {timeout: 30000}); const t = await page.evaluate(() => document.body ? document.body.innerText : '');
      console.log('=====', id, '\n' + t.replace(/\n\s*\n+/g, '\n').slice(0, 2200));
    } catch (e) { console.log('=====', id, 'ERR', e.message); }
  }
  await browser.close();
})();
