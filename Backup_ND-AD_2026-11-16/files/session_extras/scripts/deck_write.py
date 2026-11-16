import json, os, datetime, html
SC = "/tmp/claude-0/-home-user-AD-STZ-NC/16b29330-9dd7-531b-be64-f75859571416/scratchpad/scripts/"
g = {}
for p in ["deck_part1.py", "deck_part2.py", "deck_part3.py", "deck_part4.py", "deck_part5.py", "deck_part6.py"]:
    exec(open(SC + p).read(), g)
S = g["S"]
ROOT = "/tmp/claude-0/-home-user-AD-STZ-NC/16b29330-9dd7-531b-be64-f75859571416/scratchpad/deck/project/"
order, sections, n = [], {}, 0
for i, (sid, cls, body, notes, sec) in enumerate(S):
    body = body.replace("√N<sub></sub>eff", "√N_eff").replace("N<sub></sub>eff", "N_eff")
    body = body.replace('<img class="fig" style="margin-top:28px" src', '<img class="fig" src')
    import re
    # signed numbers in right-to-left text: a left-to-right mark keeps the sign before the number (+0.35, not 0.35+)
    body = re.sub(r'(?<=[\s>(/،:])([+−-]\d[\d.,]*)', '\u2066\\1\u2069', body)
    assert len(notes) <= 4000, (sid, len(notes))
    c = f' class="{cls}"' if cls else ""
    page = "" if sid == "cover" else f'<p class="pageno">{i + 1}</p>'
    html_ = f'<section id="{sid}"{c}>\n{body.strip()}\n{page}\n<aside>{html.escape(notes.strip(), quote=False)}</aside>\n</section>\n'
    open(ROOT + f"slides/{sid}.html", "w").write(html_)
    order.append(sid)
    if sec:
        n += 1; sections[f"s{n}"] = {"description": sec, "start": sid}
deck = {"v": 5, "createdOnFiles": {"v": 1, "at": datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ")}, "lists": "css",
        "format": {"v": 1, "shared": ["project/deck.css"]}, "title": "ارائهٔ بازوی جونده ND × AD", "order": order, "cover": "cover",
        "sections": sections, "faces": {"vazirmatn": {"family": "Vazirmatn", "href": "https://fonts.googleapis.com/css2?family=Vazirmatn:wght@300..800&display=swap"}},
        "designSystems": []}
json.dump(deck, open(ROOT + "deck.json", "w"), ensure_ascii=False, indent=1)
print(len(order), "slides;", max(len(s[3]) for s in S), "max notes chars")
