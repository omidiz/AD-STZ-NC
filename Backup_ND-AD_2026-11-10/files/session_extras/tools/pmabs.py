# PubMed abstracts + affiliations (text) for PMIDs. Usage: python3 pmabs.py PMID...
import sys, time, re, urllib.request, html
def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return r.read().decode("utf-8", "replace")
        except Exception:
            if i == tries - 1: raise
            time.sleep(2 ** (i + 1))
x = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=" + ",".join(sys.argv[1:]))
for art in re.findall(r"<PubmedArticle>.*?</PubmedArticle>", x, re.S):
    pm = re.search(r"<PMID[^>]*>(\d+)</PMID>", art).group(1)
    ti = html.unescape(re.sub(r"<[^>]+>", "", re.search(r"<ArticleTitle>(.*?)</ArticleTitle>", art, re.S).group(1)))
    ab = html.unescape(re.sub(r"<[^>]+>", "", " ".join(re.findall(r"<AbstractText[^>]*>(.*?)</AbstractText>", art, re.S))))
    af = sorted(set(html.unescape(a) for a in re.findall(r"<Affiliation>(.*?)</Affiliation>", art, re.S)))
    pmc = re.search(r'<ArticleId IdType="pmc">(PMC\d+)</ArticleId>', art)
    print(f"== {pm} {pmc.group(1) if pmc else ''} | {ti}\n   ABS: {ab}\n   AFF: {' || '.join(a[:120] for a in af[:6])}\n")
