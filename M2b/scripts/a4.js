const { chromium } = require('/opt/node22/lib/node_modules/playwright');
(async () => {
  const browser = await chromium.launch({ executablePath: '/opt/pw-browsers/chromium' });
  const page = await browser.newPage();
  const reqs = [];
  page.on('request', r => { const u = r.url(); if (!/\.(png|svg|css|woff2?|jpg|gif)(\?|$)/.test(u) && !/google|fonts|jquery|bootstrap|d3js|cdn/.test(u)) reqs.push(r.method() + ' ' + u); });
  await page.goto('https://archs4.org/', { waitUntil: 'networkidle', timeout: 90000 });
  const inputs = await page.$$eval('input', els => els.map(e => [e.id, e.name, e.placeholder, e.type].join('|')));
  console.log('INPUTS', inputs);
  const links = await page.$$eval('a', els => els.map(e => e.href).filter(h => /search|data|meta|api/i.test(h)));
  console.log('LINKS', [...new Set(links)].slice(0, 30));
  console.log('REQS', reqs.slice(0, 40));
  await browser.close();
})();
