const { chromium } = require('playwright');
const fs = require('fs');
(async () => {
  const b = await chromium.launch(); const p = await b.newPage();
  await p.route(/fonts\.(googleapis|gstatic)\.com/, r => r.abort());
  await p.setContent('<!doctype html><meta charset="utf-8"><body>' + fs.readFileSync(process.argv[2], 'utf8') + '</body>', { waitUntil: 'domcontentloaded' });
  fs.writeFileSync(process.argv[3], JSON.stringify(await p.evaluate('EMAILS'), null, 1));
  await b.close();
})();
