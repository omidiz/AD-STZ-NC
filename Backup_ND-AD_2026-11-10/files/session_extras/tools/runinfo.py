# SRA run metadata (runinfo CSV) for BioProjects. Usage: python3 -I runinfo.py OUTDIR PRJ1 PRJ2 ...
import sys, time, urllib.request, urllib.parse, os
out = sys.argv[1]
for prj in sys.argv[2:]:
    f = os.path.join(out, prj + ".csv")
    if os.path.exists(f) and os.path.getsize(f) > 100: continue
    q = urllib.parse.urlencode({"db": "sra", "term": prj + "[BioProject]", "retmax": 500, "usehistory": "y"})
    x = urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + q, timeout=60).read().decode()
    import re
    we, qk = re.search(r"<WebEnv>(\S+)</WebEnv>", x).group(1), re.search(r"<QueryKey>(\d+)</QueryKey>", x).group(1)
    time.sleep(0.4)
    b = urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&rettype=runinfo&retmode=text&WebEnv={we}&query_key={qk}", timeout=90).read()
    open(f, "wb").write(b); print(prj, len(b), flush=True); time.sleep(0.4)
