const { chromium } = require('playwright');
const fs = require('fs');
(async () => {
  const html = fs.readFileSync(process.argv[2], 'utf8');
  const b = await chromium.launch();
  const out = {};
  for (const [w, h, tag] of [[390, 844, 'phone'], [1200, 900, 'desk']]) {
    const p = await b.newPage({ viewport: { width: w, height: h } });
    const errs = [];
    p.on('pageerror', e => errs.push(e.message));
    p.on('console', m => { if (m.type() === 'error') errs.push(m.text()); });
    await p.route(/fonts\.(googleapis|gstatic)\.com/, r => r.abort());
    await p.setContent('<!doctype html><html lang="fa"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"></head><body>' + html + '</body></html>', { waitUntil: 'domcontentloaded' });
    await p.waitForTimeout(300);
    out[tag] = await p.evaluate(() => ({
      cards: document.querySelectorAll('article.card').length,
      reminders: document.querySelectorAll('#reminders article').length,
      fresh: document.querySelectorAll('#new article').length,
      overflowX: document.documentElement.scrollWidth - innerWidth,
      progress: document.getElementById('progress').textContent,
      links: [...document.querySelectorAll('a.btn.primary')].map(a => a.href),
    }));
    out[tag].errors = errs.filter(e => !/net::ERR_FAILED|Failed to load resource/.test(e));
    await p.screenshot({ path: tag + '.png', fullPage: false });
    if (tag === 'phone') {
      await p.locator('#card-C-14').scrollIntoViewIfNeeded();
      await p.screenshot({ path: 'phone_card.png' });
    }
    await p.close();
  }
  await b.close();
  // decode the compose links and check that every field round-trips
  const links = out.desk.links;
  out.decoded = links.map(h => {
    const u = new URL(h);
    if (u.hash) return { search: decodeURIComponent(u.hash) };
    const q = u.searchParams;
    return { to: q.get('to'), cc: q.get('cc'), su: q.get('su'), bodyStart: (q.get('body') || '').slice(0, 40), bodyLen: (q.get('body') || '').length, urlLen: h.length };
  });
  delete out.desk.links; delete out.phone.links;
  console.log(JSON.stringify(out, null, 1));
})();
