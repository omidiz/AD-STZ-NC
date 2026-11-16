import json, datetime, html, re
SC = "/tmp/claude-0/-home-user-AD-STZ-NC/16b29330-9dd7-531b-be64-f75859571416/scratchpad/"
g = {}
for p in "abcd": exec(open(SC + f"scripts/deck2_{p}.py").read(), g)
ROOT = SC + "deck2/project/"
order = []
for i, (sid, cls, body, notes) in enumerate(g["S"]):
    body = re.sub(r'(?<=[\s>(/،:])([+−-]\d[\d.,]*)', '⁦\\1⁩', body)
    assert len(notes) <= 4000, (sid, len(notes))
    c = f' class="{cls}"' if cls else ""
    open(ROOT + f"slides/{sid}.html", "w").write(f'<section id="{sid}"{c}>\n{body.strip()}\n<p class="pageno">{i + 1}</p>\n<aside>{html.escape(notes.strip(), quote=False)}</aside>\n</section>\n')
    order.append(sid)
secs = {"s1": {"description": "داده‌ها و پردازش", "start": "search"}, "s2": {"description": "امضاها و ژن و مسیر مشترک", "start": "signatures"},
        "s3": {"description": "شباهت کلی و آزمون تکرار", "start": "levels"}, "s4": {"description": "شبکه و miRNA", "start": "modhip"},
        "s5": {"description": "حساسیت و جمع‌بندی", "start": "sens"}}
deck = {"v": 5, "createdOnFiles": {"v": 1, "at": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}, "lists": "css",
        "format": {"v": 1, "shared": ["project/deck.css"]}, "title": "ارائهٔ بازوی جونده ND × AD", "order": order, "cover": order[0], "sections": secs,
        "faces": {"vazirmatn": {"family": "Vazirmatn", "href": "https://fonts.googleapis.com/css2?family=Vazirmatn:wght@300..800&display=swap"}}, "designSystems": []}
json.dump(deck, open(ROOT + "deck.json", "w"), ensure_ascii=False, indent=1)
print(len(order), "slides")
