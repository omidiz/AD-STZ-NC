// Usage: node render.js <input.html> <output.pdf> "<footer-left text>" "<title>"
const { chromium } = require('/opt/node22/lib/node_modules/playwright');
const path = require('path');

(async () => {
  const [input, output, footerText] = process.argv.slice(2);
  const browser = await chromium.launch({ executablePath: '/opt/pw-browsers/chromium' });
  const page = await browser.newPage();
  await page.goto('file://' + path.resolve(input), { waitUntil: 'networkidle' });
  await page.evaluate(() => document.fonts.ready);
  const footer = `<div style="width:100%;font-size:7.5px;color:#5f6b76;font-family:'DejaVu Sans',sans-serif;padding:0 16mm;display:flex;justify-content:space-between;">
      <span>${footerText}</span><span>Page <span class="pageNumber"></span></span></div>`;
  await page.pdf({
    path: output,
    format: 'A4',
    printBackground: true,
    displayHeaderFooter: true,
    headerTemplate: '<div></div>',
    footerTemplate: footer,
    margin: { top: '18mm', bottom: '20mm', left: '16mm', right: '16mm' },
  });
  await browser.close();
})();
