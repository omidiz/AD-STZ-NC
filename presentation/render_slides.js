// Usage: node render_slides.js <input.html> <output.pdf>
const { chromium } = require('/opt/node22/lib/node_modules/playwright');
const path = require('path');
(async () => {
  const [input, output] = process.argv.slice(2);
  const browser = await chromium.launch({ executablePath: '/opt/pw-browsers/chromium' });
  const page = await browser.newPage({ viewport: { width: 1280, height: 720 } });
  await page.goto('file://' + path.resolve(input), { waitUntil: 'networkidle' });
  await page.evaluate(() => document.fonts.ready);
  await page.pdf({ path: output, width: '1280px', height: '720px', printBackground: true,
                   margin: { top: 0, bottom: 0, left: 0, right: 0 } });
  await browser.close();
})();
