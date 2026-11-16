const { chromium } = require('playwright');
(async () => { const b = await chromium.launch(); const p = await b.newPage();
  await p.setContent(`<p id="a" dir="rtl" style="font:30px sans-serif">⁦−0.17⁩ تا ⁦+0.18⁩</p>`);
  const r = await p.evaluate(() => { const t = document.getElementById('a').firstChild; const pos = i => { const rg = document.createRange(); rg.setStart(t, i); rg.setEnd(t, i + 1); return Math.round(rg.getBoundingClientRect().left); };
    const s = t.textContent; const im = s.indexOf('−'), i0 = s.indexOf('0'); return { minus: pos(im), zero: pos(i0) }; });
  console.log(JSON.stringify(r)); await b.close(); })();
