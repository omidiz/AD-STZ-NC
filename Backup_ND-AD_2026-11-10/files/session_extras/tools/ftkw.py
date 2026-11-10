# Keyword-in-context search of a downloaded full-text XML. Usage: python3 -I ftkw.py FILE WIDTH MAXHITS PATTERN [PATTERN...]
import sys, re, html
t = open(sys.argv[1], encoding="utf-8", errors="replace").read()
t = re.sub(r"<[^>]+>", " ", t); t = html.unescape(t); t = re.sub(r"\s+", " ", t)
w, mx = int(sys.argv[2]), int(sys.argv[3])
for pat in sys.argv[4:]:
    ms = list(re.finditer(pat, t)); print(f"[{pat}] {len(ms)} hits")
    for m in ms[:mx]: print("   ..." + t[max(0, m.start() - w):m.end() + w] + "...")
