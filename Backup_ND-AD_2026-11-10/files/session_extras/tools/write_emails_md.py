import json, re, sys
SP = "/tmp/claude-0/-home-user-ad-stz-nc/0f189cc7-07bc-5679-bf1b-7840d0352f87/scratchpad/"
T = "/root/.claude/projects/-home-user-ad-stz-nc/0f189cc7-07bc-5679-bf1b-7840d0352f87.jsonl"
E = json.load(open(SP + "emails/emails.json"))
ans = None
for line in open(T):
    try: o = json.loads(line)
    except ValueError: continue
    if o.get("type") != "assistant": continue
    c = o.get("message", {}).get("content", [])
    if isinstance(c, list):
        t = "".join(x.get("text", "") for x in c if x.get("type") == "text")
        if "D-24" in t and "### الف) قالب یادآوری" in t: ans = t
sec = ans[ans.index("### الف) قالب یادآوری"):ans.index("### ب)")]
blocks = re.findall(r"```\n(.*?)```", sec, re.S)
template, items = blocks[0].rstrip(), blocks[1]
entries = re.split(r"\n\n(?=C-\d\d  )", items.strip())
sent = [x.rstrip() for x in entries if not x.startswith(("C-08", "C-10"))]
assert len(sent) == 6, [x[:4] for x in sent]

FU10 = """Dear Prof. Fryxell and Dr. Polesskaya,

Dr. Polesskaya, thank you very much for your reply and for contacting Prof. Fryxell.

Prof. Fryxell, I am following up on my email of 22 October about the hippocampal microarray data from your 2007 studies with Dr. Polesskaya ("Nicotine causes age-dependent changes in gene expression in the adolescent female rat brain", Neurotoxicol Teratol 2007, PMID 17234382; and "Chronic nicotine doses down-regulate PDE4 isoforms that are targets of antidepressants in adolescent female rats", Biol Psychiatry 2007, PMID 16814262). Dr. Polesskaya has kindly told me that she no longer has archives of these experiments and that she is happy for you to share the data with us.

If any of the following are still available, we would be very grateful:
1. the per-sample hippocampal array data (raw or normalised) with the platform annotation, by age and treatment;
2. the number of independent animals or pools on each array;
3. whether the hippocampal result in Biol Psychiatry 2007 came from the arrays or from PCR only, and whether the two papers used the same animals.

If the files no longer exist, a short note saying so would also help, so that we can record the data as unavailable.

The data will be used only for this meta-analysis, will not be shared further, and your studies will be cited.

Thank you very much for your time.

Best regards,
Hossein Omidi
University of Tehran"""
FU08 = """Dear Prof. Li,

Thank you very much for your quick and clear answer. It fully resolves our question about PRJNA910147 (whole brain; C1–C3 control, N1–N3 nicotine).

Best regards,
Hossein Omidi
University of Tehran"""

L = ["# Author data requests and reminders, 2026-10-29", "",
     "Sent by the user from Gmail on 2026-10-29 (user report; times not recorded). Reminders went as Reply / Reply all in the 22-October threads.",
     "C-08 and C-10 got no reminder: both had already replied (see Contact_Log). Section D holds the follow-ups drafted after those replies.",
     "Addresses: PubMed affiliation records or article full text; the source year of each address is in Contact_Log.", "", "---", "",
     "## A. Reminders to the 22-October contacts (C-03, C-04, C-07, C-09, C-11, C-12)", "",
     "One template; `<items>` filled with each contact's list. C-04 went to Prof. Xu only (Prof. Xue's mailbox was full on 2026-10-22).", "",
     "```", template, "```", ""]
for x in sent: L += ["```", x, "```", ""]
L += ["---", "", "## B. Extended reminders (Reply all in the 22-October thread)", ""]
for e in E:
    if e["kind"] != "reminder": continue
    L += [f"### {e['id']} — {e['who']}", "", f"**Records:** {e['records']}"]
    if e["cc"]: L += [f"**Add Cc:** {', '.join(e['cc'])}"]
    L += ["**Subject:** Re: (original subject)", "", e["body"], "", ""]
L += ["---", "", "## C. New requests (C-13 to C-22)", ""]
for e in E:
    if e["kind"] != "new": continue
    L += [f"### {e['id']} — {e['records']}", "", f"**To:** {', '.join(e['to'])}  "]
    if e["cc"]: L += [f"**Cc:** {', '.join(e['cc'])}  "]
    L += [f"**Subject:** {e['subject']}", "", e["body"], "", ""]
L += ["---", "", "## D. Follow-ups drafted 2026-10-29 (not sent yet)", "",
      "### C-10 — reply in Dr. Polesskaya's 27-October message, adding Prof. Fryxell", "",
      "**To:** kfryxell@gmu.edu  ", "**Cc:** opolesskaya@health.ucsd.edu  ",
      "**Subject:** Re: Data request – hippocampal microarray data from your 2007 adolescent nicotine studies (PMID 17234382, 16814262)", "", FU10, "",
      "### C-08 — optional thank-you (Reply in the thread)", "", FU08, ""]
open(sys.argv[1], "w", encoding="utf-8").write("\n".join(L))
json.dump({"FU10": FU10, "FU08": FU08}, open(SP + "emails/followups.json", "w"))
print(len(L), "lines")
