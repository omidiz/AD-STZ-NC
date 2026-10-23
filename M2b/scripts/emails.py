import sys,urllib.request,urllib.parse,re,time
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
def get(u):
    for t in range(5):
        try: return urllib.request.urlopen(u,timeout=60).read().decode()
        except Exception: time.sleep(3*(t+1))
    return ""
for term in sys.argv[1:]:
    ids=re.findall(r"<Id>(\d+)",get(f"{E}/esearch.fcgi?db=pubmed&retmax=40&sort=pub_date&term="+urllib.parse.quote(term)))
    print("###",term,len(ids)); time.sleep(0.5)
    if not ids: continue
    x=get(f"{E}/efetch.fcgi?db=pubmed&retmode=xml&id={','.join(ids)}")
    for art in re.findall(r"<PubmedArticle>.*?</PubmedArticle>",x,re.S):
        pmid=re.search(r"<PMID[^>]*>(\d+)",art)[1]; yr=(re.search(r"<PubDate>.*?<Year>(\d+)",art,re.S) or [0,"?"])[1]
        for au in re.findall(r"<Author .*?</Author>",art,re.S):
            ln=(re.search(r"<LastName>([^<]+)",au) or [0,""])[1]; fn=(re.search(r"<ForeName>([^<]+)",au) or [0,""])[1]
            for aff in re.findall(r"<Affiliation>([^<]+)",au):
                for em in re.findall(r"[\w.+-]+@[\w-]+(?:\.[\w-]+)+",aff):
                    print(pmid,yr,ln,fn,"|",em.rstrip("."),"|",aff[:150])
    time.sleep(0.5)
