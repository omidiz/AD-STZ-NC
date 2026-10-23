import re, html, sys, urllib.parse, urllib.request
def fetch(term, page, center="NGDC", source="TRANSCRIPTOMIC"):
    q = urllib.parse.urlencode({"searchTerm": term, "centerSelected": center, "sourceSelected": source, "pageSize": "100", "from": str(page)})
    req = urllib.request.Request("https://ngdc.cncb.ac.cn/gsa/search?" + q)
    return urllib.request.urlopen(req, timeout=60).read().decode()
def parse(t):
    t2 = re.sub(r"<script.*?</script>|<style.*?</style>", "", t, flags=re.S)
    txt = html.unescape(re.sub(r"<[^>]+>", "\n", t2)); txt = re.sub(r"\n\s*\n+", "\n", txt)
    total = re.search(r"Total Items:\s*(\d+)", txt)
    items = re.findall(r"Title:\s*\n(.*?)\nAccession:\s*\n\s*(\S+)", txt)
    return (int(total.group(1)) if total else None), items
term = sys.argv[1]
t = fetch(term, 1)
n, items = parse(t)
print(term, "total", n, "page1", len(items))
for ti, acc in items: print("  ", acc, "|", ti.strip()[:120])
