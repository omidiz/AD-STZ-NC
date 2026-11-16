const { chromium } = require('playwright'); const fs = require('fs'); const path = require('path');
(async () => {
  const root = process.argv[2]; const deck = JSON.parse(fs.readFileSync(root + '/deck.json'));
  const css = fs.readFileSync(root + '/deck.css', 'utf8');
  const b = await chromium.launch(); const p = await b.newPage({ viewport: { width: 1920, height: 1080 } });
  const res = [];
  for (const id of deck.order) {
    const s = fs.readFileSync(root + '/slides/' + id + '.html', 'utf8').replace(/<aside>[\s\S]*<\/aside>/, '');
    await p.setContent(`<html><head><link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Space+Grotesk:wght@300..700&family=Inter:wght@400;600&display=swap"><style>${css} section{width:1920px;height:1080px;box-sizing:border-box;position:relative;overflow:hidden} td,th{padding:0.35em 0.6em} p,h1,h2,h3{margin-top:0} body{margin:0}</style></head><body>${s}</body></html>`, { waitUntil: 'networkidle' });
    const r = await p.evaluate(() => { const sec = document.querySelector('section'); let max = 0, maxR = 0;
      sec.querySelectorAll('*').forEach(e => { if (e.classList.contains('pageno')) return; const q = e.getBoundingClientRect(); if (q.height > 0) { max = Math.max(max, q.bottom); } });
      return { bottom: Math.round(max), font: document.fonts.check('30px Vazirmatn') }; });
    res.push(`${id}\t${r.bottom}\t${r.bottom > 1020 ? 'OVER' : ''}\t${r.font}`);
    if (process.argv[3] && id === process.argv[3]) await p.screenshot({ path: process.argv[4] });
  }
  console.log(res.join('\n')); await b.close();
})();
