"""H0 - human arm, phase P0 (protocol 14): feasibility from metadata only. No expression data are read and no test is made.
Question: in which human tissues do BOTH conditions (smoking / nicotine phenotype and Alzheimer's disease) have analysable cohorts,
so that the two-level gate of protocol 5.3 can be assessed before any differential expression?
The smoking side is looked at first and most widely, because it is the scarce side (lesson of the rodent arm, 2026-11-15).
Steps:
  1  GEO series of the human search streams of the protocol (search/run_geo_counts.py: A AD brain, B smoking brain, C1 AD blood,
     C2 smoking blood, D other substance use, H1 miRNA), with today's counts.
  2  Sample-level search: human GEO samples whose own record mentions smoking (smoker, tobacco, nicotine, cotinine ...) together with
     a brain or a blood term. Their series are added: smoking status is often a covariate of series on another topic (alcohol,
     psychiatric, ageing), which the series-level search does not find (protocol 6.2).
  3  For every series of 1 and 2 (and the series named in Appendix B): the sample records (title, source, characteristics) from GEO.
     Per sample: tissue (as written, and brain / blood / other), smoking field and category (current / never / former /
     non-smoker = never or former not told apart / numeric / other), diagnosis field and category (AD / MCI / control / other).
  4  Tables for the gate: series x tissue with smokers and non-smokers; series x tissue with AD and controls.
Categories come from regular expressions on the depositors' words; they are a first pass for screening and are checked by hand
before any cohort is used.
Run (Kaggle or any machine with internet), from the repository root:   python analysis/human/H0_feasibility.py
Outputs (commit): analysis/human/H0_streams.tsv, H0_series.tsv.gz, H0_samples.tsv.gz, H0_cells.tsv.gz, H0_fields.tsv.gz, H0_gate_smoking.tsv,
                  H0_gate_AD.tsv and H0_summary.txt."""
import csv, collections, datetime, gzip, json, os, re, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
sys.path.insert(0, HERE + "../../search")
from run_geo_counts import Q  # noqa: E402  the search strings logged in the Search_Log

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
STREAMS = ["A_human_AD_brain", "B_human_smoking_brain", "C1_human_AD_blood", "C2_human_smoking_blood", "D_human_other_SUD_brain", "H1_miRNA_human"]
HS = '"Homo sapiens"[Organism]'
SMOKE = '(smoker OR smokers OR smoking OR nonsmoker OR "non-smoker" OR tobacco OR cigarette OR nicotine OR cotinine OR "pack years" OR "pack-years" OR packyears)'
ADW = '(Alzheimer OR Alzheimers OR "Alzheimer\'s" OR "mild cognitive impairment")'
BRAINW = '(brain OR cortex OR prefrontal OR hippocampus OR accumbens OR striatum OR postmortem OR "post-mortem" OR cerebellum OR amygdala OR entorhinal OR gyrus)'
BLOODW = '(blood OR PBMC OR leukocyte OR leukocytes OR monocyte OR monocytes OR lymphocyte OR lymphocytes OR neutrophil OR plasma OR serum)'
GSM_Q = {"GSM_smoking_brain": f"{SMOKE} AND {BRAINW} AND {HS} AND gsm[ETYP]",
         "GSM_smoking_blood": f"{SMOKE} AND {BLOODW} AND {HS} AND gsm[ETYP]",
         # added 2026-12-23: AD samples in series whose own text does not say Alzheimer (e.g. multi-disease brain banks)
         "GSM_AD_brain": f"{ADW} AND {BRAINW} AND {HS} AND gsm[ETYP]",
         "GSM_AD_blood": f"{ADW} AND {BLOODW} AND {HS} AND gsm[ETYP]"}
MIN_GSM = {"GSM_smoking_brain": 4, "GSM_smoking_blood": 4, "GSM_AD_brain": 4, "GSM_AD_blood": 4}  # matched samples a series needs to be taken from the sample-level search (blood lowered from 10, 2026-12-23)
KNOWN = ["GSE171936", "GSE20568", "GSE84422", "GSE30272", "GSE44456", "GSE181804"]  # protocol, Appendix B

K_SMOKE = re.compile(r"smok|tobacco|nicotin|cotinin|cigar|pack.?year", re.I)
K_TISSUE = re.compile(r"tissue|region|brain|cell.?type|sample.?type|source|organ\b", re.I)
K_DIAG = re.compile(r"diagnos|disease|status|group|condition|phenotype|braak|cerad|dementia|alzheimer|case|control|cdr|cognit|patholog", re.I)
K_KEEP = re.compile(r"smok|tobacco|nicotin|cotinin|cigar|pack|tissue|region|brain|cell.?type|diagnos|disease|status|group|condition|phenotype|braak|cerad|"
                    r"dementia|alzheimer|cdr|cognit|alcohol|drug|substance|sex|gender|age|pmi|post.?mortem|rin\b|ph\b|cause|race|ethnic|batch|apoe", re.I)
BRAIN = re.compile(r"brain|cortex|cortical|hippocamp|\bhippo\b|accumbens|striatum|striatal|caudate|putamen|amygdal|cerebel|frontal|temporal|parietal|"
                   r"occipital|cingulate|insula|entorhinal|thalam|nigra|dlpfc|\bba ?\d+|gyrus|midbrain|tegment|\bvta\b|locus coeruleus|raphe|habenula|"
                   r"olfactory bulb|claustrum|pallid|subiculum|dentate|precuneus|neuron|astrocyte|microglia|white matter|grey matter|gray matter|pons|medulla|"
                   r"\b(nac|erc|crb|hpc|sacc|dacc|mdd?t)\b",  # LIBD-style region codes (GSE174409 'nac', GSE125895 'erc', 'crb'): added after round 2
                   re.I)  # stage-2 fix: VTA, insula, 'hippo', olfactory bulb, 'cerebelum' and other regions were classed 'other'
INVITRO = re.compile(r"cell line|ipsc|organoid|cultur|immortali|lymphoblastoid|(?<!plasma)(?<!serum)(?<!blood)-derived|derived from ipsc|"
                     r"\bin vitro\b", re.I)  # 'plasma-derived exosomes' are blood, 'iPSC-derived neurons' are not
NOT_BRAIN = re.compile(r"kidney|renal|adrenal|liver|hepat|lung|bronch|airway|nasal|skin|muscle|heart|cardiac|adipose|colon|intestin|stomach|"
                       r"pancrea|breast|prostate|placenta|cord blood|tumou?r|cancer|carcinoma|glioma|glioblastoma|cell line|ipsc|organoid", re.I)  # fix of 2026-12-23
BLOOD = re.compile(r"blood|pbmc|mononuclear|leu[ck]ocyte|monocyte|lymphocyte|neutrophil|granulocyte|eosinophil|basophil|platelet|plasma|serum|\bsera\b|"
                   r"t.?cell|\bb.?cells?\b|\bnk.?cells?\b|natural killer|cd4|cd8|cd14|cd19|buffy|tempus|paxgene", re.I)  # stage-2 fix: Tempus, B cells, platelets
NOT_BLOOD = re.compile(r"cord blood|tumou?r|carcinoma|lymph node|bone marrow|tonsil|spleen|thymus|bronch|alveolar|lavage|sputum|synovi|ascites|"
                       r"pleural|cerebrospinal|\bcsf\b|saliva|urine|milk|lymphoma|leuka?emia|myeloma", re.I)


WORKERS = int(os.environ.get("WORKERS", "8"))  # parallel network requests per notebook (the work is network-bound; the throttle keeps each host's limit)
NCBI_KEY = os.environ.get("NCBI_API_KEY", "")


class Throttle:
    """Per-host request rate, shared by all threads of the process. NCBI allows 3 requests/s per IP without an API key; with a key,
    10/s per key for E-utilities, shared by all notebooks that use the key (PARALLEL notebooks at once, default 5). The GEO web pages
    and the other NCBI pages stay at 2.8/s per IP; other hosts at 8/s."""
    def __init__(self):
        import threading
        self.lock, self.next = threading.Lock(), {}

    def rate(self, host):
        if host == "eutils.ncbi.nlm.nih.gov" and NCBI_KEY:
            return max(1.0, 9.5 / int(os.environ.get("PARALLEL", "5") or 5))
        if host.endswith("ncbi.nlm.nih.gov") and not host.startswith("ftp."):
            return 2.8
        return 8.0

    def wait(self, url):
        host = urllib.parse.urlsplit(url).hostname or ""
        with self.lock:
            now = time.monotonic(); t = max(now, self.next.get(host, 0.0)); self.next[host] = t + 1.0 / self.rate(host)
        if t > now:
            time.sleep(t - now)


THROTTLE = Throttle()


def get(url, params=None, tries=5, timeout=300):
    if NCBI_KEY and "eutils.ncbi.nlm.nih.gov" in url:
        params = dict(params or {}, api_key=NCBI_KEY)
    u = url + ("?" + urllib.parse.urlencode(params) if params else "")
    err = None
    for i in range(tries):
        THROTTLE.wait(u)
        try:
            return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "geo-metadata-screen"}), timeout=timeout).read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            err = e; time.sleep((20 if "429" in str(e) else 2) * (i + 1))
    raise RuntimeError(f"{err}: {u[:120]}")


def search(term):
    """All gds records of a search: list of esummary dicts."""
    x = get(E + "esearch.fcgi", {"db": "gds", "term": term, "usehistory": "y", "retmax": 0})
    n = int(re.search(r"<Count>(\d+)</Count>", x).group(1))
    we = re.search(r"<WebEnv>(\S+)</WebEnv>", x).group(1); qk = re.search(r"<QueryKey>(\d+)</QueryKey>", x).group(1)
    out = []
    for start in range(0, n, 500):
        for t in range(10):  # 10 tries (was 5); a page still missing is reported in H0_streams.tsv (retrieved < count)
            try:
                j = json.loads(get(E + "esummary.fcgi", {"db": "gds", "query_key": qk, "WebEnv": we, "retstart": start, "retmax": 500, "retmode": "json"}))
                if "result" in j:
                    out += [j["result"][u] for u in j["result"]["uids"]]; break
            except Exception:  # noqa: BLE001
                pass
            time.sleep(3 * (t + 1))
    return n, out


def samples_of(gse):
    """Sample records of a series (GEO SOFT, brief view): list of dicts for the human samples."""
    txt = get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi", {"acc": gse, "targ": "gsm", "form": "text", "view": "brief"})
    out, cur = [], None
    for line in txt.split("\n"):
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=")[-1].strip(), "title": "", "source": "", "desc": "", "org": "", "platform": "", "strategy": "", "molecule": "", "char": []}
            out.append(cur)
        elif cur is not None and line.startswith("!Sample_"):
            k, _, v = line.partition(" = "); k = k[8:]; v = v.strip()
            if k == "title": cur["title"] = v
            elif k in ("source_name_ch1", "source_name_ch2"):  # two-colour arrays often describe the sample in channel 2 (fix of 2026-12-23)
                cur["source"] = (cur["source"] + " / " + v) if cur["source"] else v
            elif k == "organism_ch1": cur["org"] = v
            elif k == "description": cur["desc"] = (cur["desc"] + " " + v)[:400]
            elif k == "platform_id": cur["platform"] = v
            elif k == "library_strategy": cur["strategy"] = v
            elif k == "molecule_ch1": cur["molecule"] = v
            elif k in ("characteristics_ch1", "characteristics_ch2"):
                kk, sep, vv = v.partition(":")
                cur["char"].append((kk.strip().lower(), vv.strip()) if sep else ("", v))
    return [s for s in out if "Homo sapiens" in s["org"]]


# ---- classification rules, revised 2026-12-23 after the audit of every smoking key/value and every AD-stream series (see H0_REPORT.md) ----
MISSING = re.compile(r"^(na|n/a|n\.a\.?|nan|unknown|unk|uk|u|--|-|\?|missing|missed|not available|not applicable|not stated|unknown \(not stated\)|null|"
                     r"don't know|indeterminant|indeterminate|uncertain|random|)$")
SMOKE_OTHER_EXPOSURE = re.compile(r"maternal|mother|paternal|parent|passive|second.?hand|sidestream|environmental|in utero|prenatal|pregnan|mjsmoke|"
                                  r"marijuana|cannabis|e.?cig|vap|waterpipe|hookah|smokeany|household|exposure to", re.I)
SMOKE_DOSE = re.compile(r"pack|year|per day|per week|/day|/week|amount|number|cotinin|dose|cigarettes? smoked|start|stop|\bage\b|duration|"
                        r"time since|intensity|\bcpd\b|\bng\b|pkyr", re.I)
SMOKE_HISTORY = re.compile(r"history|ever|lifetime", re.I)


def smoke_word(v):
    """Category of a smoking word: current / former / never / non (never or former, not told apart) / ever (smoker, current or
    former not told apart, or a 'yes' whose meaning is not stated) / missing / other."""
    v = v.lower().strip().replace("_", " ")
    if MISSING.match(v):
        return "missing"
    if re.search(r"never|^nev$", v):
        return "never"
    if re.search(r"passive|second.?hand|waterpipe|hookah|e.?cig|vaper|common reference|pool", v):
        return "exposure_other"
    if re.search(r"former|ex[- ]?smok|^ex\b|past|quit|stop|previous|^fs$|^es$|^f$|^q$|cessation", v):
        return "former"
    if re.search(r"^ever\b|^e$|ever[- ]?smok|\d-ever", v):
        return "ever"
    if re.search(r"non[- ]?smok|^non\b|^no\b|^n$|^ns$|^nsnd$|negative|^false$|^none$|no nicotine|^ctrl?$|^controls?$", v):
        return "non"
    if re.search(r"current|^smokers?\b|^yes\b|^y$|positive|^true$|^smoking$|^smoke$|^s$|^sm$|^cs$|^c$|active|occasional|light|heavy|daily|^sd$|"
                 r"^cases?$|^nicotine$|present|\bsmokers?\b", v):
        return "current"
    if re.fullmatch(r"\d+ ?(years?|yrs?)|a smoker.*", v):
        return "ever"
    return "other"


def legend(key):
    """Code legend written in a smoking key, e.g. 'smoking (0=no, 1=yes)' or 'smoking (0, 1 and 2, which represent never, former and current)'."""
    k = key.lower()
    if "represent" in k:
        digits = re.findall(r"\d", k.split("represent")[0])
        words = [w.strip() for w in re.split(r",|\band\b", k.split("represent")[1].split(")")[0]) if w.strip()]
        return dict(zip(digits, words)) if len(digits) == len(words) else {}
    return {d: w.strip() for d, w in re.findall(r"(\d)\s*=\s*([a-z][a-z ]*?)(?=[,;)]|\s+\d|$)", k)}


def smoke_cat(key, val, values=()):
    """Smoking category of one key/value; `values` are all values of this key in the series (to read 0/1 codes)."""
    v, k = val.lower().strip(), key.lower()
    if SMOKE_OTHER_EXPOSURE.search(k):
        return "exposure_other"  # not the donor's own tobacco smoking: never counted
    num = re.fullmatch(r"\d+(\.\d+)?", v)
    if SMOKE_DOSE.search(k):
        return "numeric"
    if num:
        lg = legend(k)
        if v in lg:
            return smoke_word(lg[v])
        nums = {float(x) for x in values if re.fullmatch(r"\d+(\.\d+)?", str(x).strip())}
        x = float(v)
        if nums and nums <= {0.0, 1.0}:
            if re.search(r"current|now|at death|present", k):
                return "non" if x == 0 else "current"
            if SMOKE_HISTORY.search(k):
                return "never" if x == 0 else "ever"
            return "non" if x == 0 else "ever"  # 1 = smoker, current or ever not stated
        if nums and max(nums) > 3:
            return "non" if x == 0 else "ever"  # a count (e.g. cigarettes per day) under a plain smoking key
        return "coded_unclear"  # 0/1/2 or 1/2/3 codes with no legend
    c = smoke_word(v)
    if c == "non" and any(smoke_word(str(x).lower().strip()) == "former" for x in values):
        c = "never"  # stage-2 fix: when the same field also lists former smokers (e.g. GSE44456 'smoker: Yes / Ex / No'), 'No' means never
    if SMOKE_HISTORY.search(k) and not re.search(r"current|status", k):
        c = {"current": "ever", "non": "never"}.get(c, c)  # 'smoking history: yes' means ever smoked
    return c


# 'former cigarette smoker' (E-MTAB-12751) was read as current: an optional 'cigarette' / 'tobacco' between the words (Screen 3, 2026-12-30)
SMOKE_TEXT = [("never", r"never[- ]?((cigarette|tobacco)[- ])?smok"), ("former", r"\b(ex|former|past|previous)[- ]?((cigarette|tobacco)[- ])?smok|\bquit(ted)? smok|stopped smok"),
              ("non", r"\bnon[- ]?((cigarette|tobacco)[- ])?smok"), ("current", r"\bcurrent[- ]?((cigarette|tobacco)[- ])?smok|\bsmokers?\b")]
SMOKE_TEXT_VALUE = SMOKE_TEXT[:3] + [("non", r"\bno[- ]smok|not smok"), ("current", r"\bcurrent[- ]?smok|\bsmokers?\b|\bsmoking\b|^cigarettes?$")]


def smoke_sample(ch, kv, text):
    """Smoking category of a sample and where it came from ('field', 'text' or ''). ch: characteristics; kv: key -> values in the series."""
    sm = [(k, v) for k, v in ch if K_SMOKE.search(k)]
    if not sm:
        # no smoking key: first the VALUES of the other characteristics, e.g. 'cohort: Severe asthma, smoking' (GSE69683), 'diagnosis: Never
        # Smoker' (GSE56768), 'subject type: Smoker Controls' (GSE54837), 'variable-condition: nonsmoking' (GSE220113) (fix of 2026-12-23, stage 2)
        for k, v in ch:
            if re.search(r"smok|cigarette", v, re.I):
                if SMOKE_OTHER_EXPOSURE.search(v) or re.search(r"e-?cig|vap|heated tobacco", v, re.I):
                    return "exposure_other", "value"
                for cat, rx in SMOKE_TEXT_VALUE:
                    if re.search(rx, v, re.I):
                        return cat, "value"
        for cat, rx in SMOKE_TEXT:  # then the sample's own title, source or description (fix of 2026-12-23)
            if re.search(rx, text, re.I):
                return cat, "text"
        return "none", ""
    cats = [(smoke_cat(k, v, kv.get(k, ())), bool(SMOKE_HISTORY.search(k) and not re.search(r"current|status|at death", k))) for k, v in sm]
    status = [c for c, hist in cats if not hist]; hist = [c for c, h in cats if h]
    explicit = {c for c in status if c in ("current", "former", "never")}
    if len(explicit) == 1:
        return explicit.pop(), "field"
    if len(explicit) > 1:
        return "conflict", "field"
    if "non" in status:
        return ("former" if any(c in ("ever", "current", "former") for c in hist) else "never" if "never" in hist else "non"), "field"
    if "ever" in status:
        return ("never" if "never" in hist else "ever"), "field"
    for c in ("former", "never", "ever"):
        if c in hist:
            return c, "field"
    for c in ("coded_unclear", "numeric", "exposure_other", "missing"):
        if c in [x for x, _ in cats]:
            return c, "field"
    return "other", "field"


OTHER_DEMENTIA = re.compile(r"frontotemporal|\bftd|bvftd|\bftld|ppa\b|vascular dementia|\bvad\b|\bvcid\b|lewy|\bdlb\b|\blbd\b|\bpdd\b|parkinson|\bpd\b|"
                            r"huntington|\bhd\b|\bals\b|\bmnd\b|creutzfeldt|prion|\bpsp\b|corticobasal|\bcbd\b|\bmsa|hiv|down syndrome|trisomy|\bds\b|"
                            r"\bnph\b|hydrocephalus|\btbi\b|\bcte\b|schizo|bipolar|multiple sclerosis|\bms\b|caa\b|cerebral amyloid angiopathy|"
                            r"depress|autism|epilep|stroke|glioma", re.I)
CONTROL_PHRASES = re.compile(r"non[- ]?ad\b|not ad\b|non[- ]?alzheimer|non[- ]?demented|no dementia|without dementia|non[- ]?neurological|"
                             r"cognitively (normal|unimpaired|intact|healthy)|neurologically normal|no cognitive impairment|no ci\b", re.I)
AD_RX = re.compile(r"alzheimer|(^|[^a-z])(ad|sad|fad|eoad|load|lad|earlyad|latead|ad dementia|admci)([^a-z]|$)|early.?onset ad|late.?onset ad|dementia", re.I)
CTRL_RX = re.compile(r"control|normal|healthy|unaffected|(^|[^a-z])(ctl|ctrl|ctr|nd|nc|hc|cn|nci|cu|nd|non)([^a-z+]|$)|CTRLWORD", re.I)


def diag_cat(text):
    """AD / MCI / control / other_disease / ambiguous / other, from the values of the diagnosis fields (or title and source)."""
    t = CONTROL_PHRASES.sub(" CTRLWORD ", text.replace("_", " "))
    if re.search(r"mild cognitive|\bmci\b|\bamci\b|prodromal", t, re.I) and not re.search(r"alzheimer|dementia|(^|[^a-z])ad([^a-z]|$)", t, re.I):
        return "MCI"
    ad, other, ctrl = bool(AD_RX.search(t)), bool(OTHER_DEMENTIA.search(t)), bool(CTRL_RX.search(t))
    if ad and other:
        return "other_disease" if not re.search(r"alzheimer|(^|[^a-z])ad([^a-z]|$)", t, re.I) else "AD_mixed"
    if other:
        return "other_disease"
    if ad and ctrl:
        return "ambiguous"
    if ad:
        return "AD"
    if ctrl:
        return "control"
    return "other"


def tissue_of(ch, source):
    """Tissue as written: region keys first, then tissue keys, then other tissue-like keys; never a key about a brain bank, institution,
    cell sorting or hemisphere, and never a numeric value (fix of 2026-12-23)."""
    tk = [(k, v) for k, v in ch if K_TISSUE.search(k) and not K_SMOKE.search(k)
          and not re.search(r"bank|institut|site|center|centre|sort|left|right|hemisphere|\bside\b|location|lef\b", k)
          and not re.fullmatch(r"[-\d.,\s]*|na|n/a|", v.lower())]
    tis = (next((v for k, v in tk if re.search(r"region|area", k)), "") or next((v for k, v in tk if "tissue" in k), "")
           or next((v for k, v in tk), "") or source)
    # blood with a separate cell-type field (e.g. GSE220113 tissue 'peripheral blood', cell type 'B cells'): keep the cell type (stage 2 fix)
    cell = next((v for k, v in ch if re.search(r"cell.?type|cell", k) and re.search(r"pbmc|mononuclear|monocyte|lymphocyte|\b[tb].?cells?\b|"
                 r"\bcd\d|neutrophil|\bnk\b|leu[ck]ocyte|granulocyte|macrophage", v, re.I)), "")
    return f"{tis} / {cell}" if cell and cell.lower() not in tis.lower() and re.search(r"blood", tis, re.I) else tis


def describe(s, kv=None):
    """Tissue, smoking and diagnosis of one sample. kv: key -> all values of that key in the series."""
    ch, kv = s["char"], kv or {}
    cat, src = smoke_sample(ch, kv, f"{s['title']} | {s['source']} | {s.get('desc', '')}")
    tis = tissue_of(ch, s["source"])
    text = f"{tis} {s['source']}"
    # stage-2 fix: blood written in the tissue field is blood even when the study is about cancer or another organ (the study focus is a
    # confounder, not a tissue); in vitro material, cord blood and other body fluids stay 'other'
    if INVITRO.search(text) or re.search(r"cord blood", text, re.I):
        tclass = "other"
    elif BLOOD.search(tis) and not NOT_BLOOD.search(tis) and not BRAIN.search(tis):
        tclass = "blood"
    else:
        tclass = "other" if NOT_BRAIN.search(text) else "brain" if BRAIN.search(text) else "blood" if BLOOD.search(text) and not NOT_BLOOD.search(text) else "other"
    dg = [(k, v) for k, v in ch if K_DIAG.search(k) and not K_SMOKE.search(k) and not K_TISSUE.search(k)]
    dtext = " | ".join(f"{k}: {v}" for k, v in dg[:3])
    # single-letter codes, only in a field named exactly disease / disease status / diagnosis (e.g. GSE44768 'disease: A' / 'N');
    # in other fields (assessment group, blood group, amyloid stage, tumour/normal) a letter is not a diagnosis
    vals = [("AD" if v.strip().upper() == "A" else "control" if v.strip().upper() == "N" else v)
            if re.fullmatch(r"disease|disease status|disease state|diagnosis", k) else v for k, v in dg]
    # titles and sources without long IDs: a UUID such as 'bffe28e9-...-ad8c-...' must not read as 'AD' (E-MTAB-5200; Screen 2 review)
    tsrc = re.sub(r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b|\b(?=[0-9a-z]*\d)[0-9a-z]{12,}\b", " ",
                  f"{s['title']} | {s['source']}", flags=re.I)
    dcat = diag_cat(" | ".join(vals)) if dg else diag_cat(tsrc)
    if dcat == "other" and dg:  # the diagnosis fields say nothing usable: the title and source (e.g. GSE243292 'Brain, Alzheimer's Disease, sample 8')
        t = diag_cat(tsrc)
        if t != "other":
            dcat = t
    # 'AD' is alcohol dependence in alcohol studies or atopic dermatitis (E-MTAB-16535) (GSE62699 'alcohol dependence (AD)'; GSE161986 'diagnosis: alcohol' with 'AD' in the
    # titles): no AD call when the series' diagnosis fields name alcohol and nothing names Alzheimer or dementia (Screen 2 review)
    if dcat in ("AD", "AD_mixed"):
        dvals = " ".join(v for k, vs in kv.items() if K_DIAG.search(k) and not K_SMOKE.search(k) for v in vs) + " " + dtext
        if re.search(r"alcohol|ethanol|dermatitis|atopic|eczema", dvals, re.I) and not re.search(r"alzheimer|dementia|braak|cerad", dvals, re.I):
            dcat = "other"
    if dcat == "other":  # CDR alone: 0 = control, 0.5 = MCI, >= 1 = dementia (AD to be checked by hand)
        m = next((v for k, v in dg if re.search(r"\bcdr\b|clinical dementia rating", k)), None) or \
            next((x.group(1) for x in [re.search(r"\bcdr:?\s*([\d.]+)", dtext)] if x), None)
        try:
            x = float(m); dcat = "control" if x == 0 else "MCI" if x == 0.5 else "AD"
        except (TypeError, ValueError):
            if any(re.search(r"braak|cerad|\babc\b|neuritic|plaque|tangle|thal", k) for k, _ in dg):
                dcat = "pathology_only"
    return tis.lower()[:60], tclass, cat, dcat, dtext.lower()[:80], src


def collect():
    """P0 searches (streams A-H1 and the sample-level streams), the protocol's known series and the S2a accessions."""
    found = collections.defaultdict(set); info = {}; streams = []
    for st in STREAMS:
        n, recs = search(Q[st])
        for r in recs:
            g = "GSE" + str(r.get("gse", "")).split(";")[0] if r.get("entrytype") != "GSE" else r.get("accession", "")
            found[g].add(st[:2].rstrip("_"))
            info[g] = {"title": r.get("title", ""), "type": r.get("gdstype", ""), "n_geo": r.get("n_samples", ""), "pdat": r.get("pdat", ""),
                       "pubmed": ";".join(map(str, r.get("pubmedids", []))), "taxon": r.get("taxon", "")}
        streams.append((st, n, len(recs), len(recs), Q[st])); print(f"{st}: {n} series ({len(recs)} retrieved)", flush=True)
    for st, q in GSM_Q.items():
        n, recs = search(q)
        per = collections.Counter()
        for r in recs:
            for g in str(r.get("gse", "")).split(";"):
                if g:
                    per["GSE" + g] += 1
        keep = [g for g, c in per.items() if c >= MIN_GSM[st]]
        for g in keep:
            found[g].add(st)
        streams.append((st, n, len(recs), len(keep), q)); print(f"{st}: {n} samples ({len(recs)} retrieved) in {len(per)} series; {len(keep)} series with >= {MIN_GSM[st]} matched samples", flush=True)
    for g in KNOWN:
        found[g].add("known")
    # stage 2 (S2a search completion): new GEO accessions from Europe PMC, Expression Atlas, OmicsDI, SuperSeries links and the rodent hand-over
    xf = HERE + "stage2/S2_extra_accessions.tsv"
    if os.path.exists(xf):
        with open(xf) as h:
            xs = [r["accession"] for r in csv.DictReader(h, delimiter="\t") if r["feed"] == "H0" and re.fullmatch(r"GSE\d+", r["accession"])]
        for g in xs:
            found[g].add("S2a")
        streams.append(("S2a_extra_accessions", len(xs), len(xs), len(xs), "stage2/S2_extra_accessions.tsv (feed = H0)"))
        print(f"S2a extra accessions: {len(xs)}", flush=True)
    return found, info, streams


def read_series(todo):
    """Sample records of the series, WORKERS requests in parallel (rate-limited per host)."""
    def one(g):
        try:
            return g, samples_of(g), ""
        except Exception as e:  # noqa: BLE001
            return g, [], f"ERROR {str(e)[:80]}"
    raw = {}
    with ThreadPoolExecutor(WORKERS) as ex:
        for n, (g, S, err) in enumerate(ex.map(one, todo), 1):
            raw[g] = (S, err)
            if n % 200 == 0:
                print(f"  {n} / {len(todo)}", flush=True)
    return raw


def _classify(item):
    g, S = item
    kv = collections.defaultdict(set)
    for s in S:
        for k, v in s["char"]:
            kv[k].add(v)
    return g, [describe(s, kv) for s in S]


def main():
    """H0_MODE=all (default): search, read and build. H0_MODE=shard with SHARD / NSHARDS: search, read the series whose number modulo
    NSHARDS is SHARD, save the part (stage2/parts/H0/). H0_MODE=merge with NSHARDS: build the outputs from all parts."""
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    mode, N, k = os.environ.get("H0_MODE", "all"), int(os.environ.get("NSHARDS", "1") or 1), int(os.environ.get("SHARD", "0") or 0)
    pdir = os.environ.get("H0_PARTS", HERE + "stage2/parts/H0/").rstrip("/") + "/"
    if mode == "merge":
        found, info, streams, raw = collections.defaultdict(set), {}, [], {}
        for i in range(N):
            with gzip.open(pdir + f"part_{i}of{N}.json.gz", "rt") as h:
                d = json.load(h)
            for g, v in d["found"].items():
                found[g] |= set(v)
            info.update(d["info"]); raw.update({g: tuple(v) for g, v in d["raw"].items()})
            if i == 0:
                streams = [tuple(x) for x in d["streams"]]
        print(f"merged {N} parts: {len(raw)} series", flush=True)
    else:
        found, info, streams = collect()
        todo = sorted(found)
        if N > 1:
            todo = [g for g in todo if int(g[3:]) % N == k]
        print(f"series to read: {len(todo)}" + (f" (shard {k} of {N})" if N > 1 else ""), flush=True)
        raw = read_series(todo)
        if mode == "shard":
            os.makedirs(pdir, exist_ok=True)
            with gzip.open(pdir + f"part_{k}of{N}.json.gz", "wt") as h:
                json.dump({"shard": k, "nshards": N, "date_run": now, "streams": streams, "found": {g: sorted(found[g]) for g in todo},
                           "info": {g: info[g] for g in todo if g in info}, "raw": {g: list(v) for g, v in raw.items()}}, h)
            print(f"part written: {pdir}part_{k}of{N}.json.gz ({len(raw)} series)", flush=True)
            return
    build(found, info, streams, raw, now)


def build(found, info, streams, raw, now):
    """Classification of every sample (4 processes) and all H0 outputs."""
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(os.environ.get("CPUS", "4"))) as px:
        D_by = dict(px.map(_classify, [(g, raw[g][0]) for g in sorted(raw)], chunksize=20))
    series, cells, fields, samples = [], collections.Counter(), collections.Counter(), []
    for g in sorted(raw):
        S, err = raw[g]
        D = D_by[g]
        plat = collections.Counter(s["platform"] for s in S)
        for s, (tis, tclass, cat, dcat, dtext, src) in zip(S, D):
            cells[(g, s["platform"], tclass, tis, cat, dcat, dtext, src)] += 1
            samples.append((g, s["gsm"], s["platform"], tclass, tis, cat, src, dcat))
            for k, v in s["char"]:
                if K_KEEP.search(k):
                    fields[(g, k[:50], v[:60])] += 1
        sm_keys = sorted({k for s in S for k, _ in s["char"] if K_SMOKE.search(k)})
        c_sm = collections.Counter(d[2] for d in D); c_t = collections.Counter(d[1] for d in D); c_d = collections.Counter(d[3] for d in D)
        top_t = collections.Counter(d[0] for d in D).most_common(4)
        i = info.get(g, {})
        series.append({"GSE": g, "found_by": ";".join(sorted(found[g])), "title": i.get("title", ""), "type": i.get("type", ""), "n_geo": i.get("n_geo", ""),
                       "n_human_read": len(S), "platforms": ";".join(f"{p}({n})" for p, n in plat.most_common(4)),
                       "strategy": ";".join(sorted({s["strategy"] for s in S if s["strategy"]})), "molecule": ";".join(sorted({s["molecule"] for s in S if s["molecule"]}))[:60],
                       "brain": c_t["brain"], "blood": c_t["blood"], "other_tissue": c_t["other"], "top_tissues": "; ".join(f"{t} ({n})" for t, n in top_t),
                       "smoking_keys": "; ".join(sm_keys)[:120], "current": c_sm["current"], "never": c_sm["never"], "non": c_sm["non"], "former": c_sm["former"],
                       "ever": c_sm["ever"], "smoking_coded_unclear": c_sm["coded_unclear"], "smoking_conflict": c_sm["conflict"],
                       "smoking_numeric": c_sm["numeric"], "smoking_missing": c_sm["missing"], "smoking_exposure_other": c_sm["exposure_other"],
                       "smoking_other": c_sm["other"], "no_smoking_field": c_sm["none"], "smoking_from_text": sum(1 for d in D if d[5] in ("text", "value")),
                       "AD": c_d["AD"], "MCI": c_d["MCI"], "control": c_d["control"], "other_disease": c_d["other_disease"], "AD_mixed": c_d["AD_mixed"],
                       "ambiguous": c_d["ambiguous"], "pathology_only": c_d["pathology_only"], "diag_other": c_d["other"],
                       "pubmed": i.get("pubmed", ""), "pdat": i.get("pdat", ""), "status": err or "ok"})

    def write(name, header, rows, gz=True):
        op = (lambda f: gzip.GzipFile(f, "wb", mtime=0)) if gz else (lambda f: open(f, "wb"))
        with op(HERE + name) as h:
            h.write(("\t".join(header) + "\n" + "".join("\t".join(str(x).replace("\t", " ").replace("\n", " ") for x in r) + "\n" for r in rows)).encode())

    write("H0_streams.tsv", ["stream", "count", "retrieved", "series_taken", "date_run", "query"], [(s, n, r, k, now, q) for s, n, r, k, q in streams], gz=False)
    cols = list(series[0])
    write("H0_series.tsv.gz", cols, [[r[c] for c in cols] for r in series])
    write("H0_cells.tsv.gz", ["GSE", "platform", "tissue_class", "tissue", "smoking", "diagnosis", "diagnosis_text", "smoking_source", "n"], [(*k, n) for k, n in sorted(cells.items())])
    # one row per sample and series: a sample shared by two series (SuperSeries / SubSeries, reused samples) shows the overlap exactly
    write("H0_samples.tsv.gz", ["GSE", "GSM", "platform", "tissue_class", "tissue", "smoking", "smoking_source", "diagnosis"], sorted(samples))
    nvals = collections.Counter((g, k) for g, k, _ in fields)
    write("H0_fields.tsv.gz", ["GSE", "key", "value", "n", "distinct_values_of_key"],
          [(g, k, v, n, nvals[(g, k)]) for (g, k, v), n in sorted(fields.items()) if nvals[(g, k)] <= 40])

    # gate tables: series x platform x tissue
    agg = collections.defaultdict(collections.Counter)
    for (g, p, tclass, tis, cat, dcat, _, src), n in cells.items():
        a = agg[(g, p, tclass, tis)]
        a["sm_" + cat] += n; a["dx_" + dcat] += n; a["n"] += n
        if src in ("text", "value"):
            a["sm_from_text"] += n
        if cat in ("current",):
            a["cur_" + dcat] += n
        if cat in ("never", "non"):
            a["nonsm_" + dcat] += n
    meta = {r["GSE"]: r for r in series}
    sm_rows, ad_rows = [], []
    for (g, p, tclass, tis), a in agg.items():
        m = meta[g]; non = a["sm_never"] + a["sm_non"]
        if a["sm_current"] + a["sm_ever"] >= 2 and non >= 2 and tclass in ("brain", "blood"):  # strict smaller group: current v never/non; ever is shown apart
            sm_rows.append((tclass, g, p, tis, a["n"], a["sm_current"], a["sm_never"], a["sm_non"], a["sm_former"], min(a["sm_current"], non),
                            a["sm_ever"], a["sm_coded_unclear"] + a["sm_conflict"], a["sm_from_text"],
                            a["cur_control"], a["nonsm_control"], a["cur_AD"], a["nonsm_AD"], a["cur_other"], a["nonsm_other"],
                            m["type"], m["strategy"], m["found_by"], m["smoking_keys"], m["title"][:110]))
        if a["dx_AD"] >= 2 and a["dx_control"] >= 2 and tclass in ("brain", "blood"):
            ad_rows.append((tclass, g, p, tis, a["n"], a["dx_AD"], a["dx_control"], a["dx_MCI"], min(a["dx_AD"], a["dx_control"]),
                            a["dx_other_disease"] + a["dx_AD_mixed"], a["dx_ambiguous"],
                            a["sm_current"], non, m["type"], m["strategy"], m["found_by"], m["title"][:110]))
    sm_rows.sort(key=lambda r: (r[0], -r[9])); ad_rows.sort(key=lambda r: (r[0], -r[8]))
    write("H0_gate_smoking.tsv", ["tissue_class", "GSE", "platform", "tissue", "n_samples", "current", "never", "non_smoker", "former", "smaller_group", "ever_smoker_unclear", "coded_unclear_or_conflict", "smoking_from_text",
                                  "current_in_controls", "nonsmokers_in_controls", "current_in_AD", "nonsmokers_in_AD", "current_other_dx", "nonsmokers_other_dx",
                                  "type", "strategy", "found_by", "smoking_keys", "title"], sm_rows, gz=False)
    write("H0_gate_AD.tsv", ["tissue_class", "GSE", "platform", "tissue", "n_samples", "AD", "control", "MCI", "smaller_group", "other_disease", "ambiguous", "current_smokers", "non_smokers",
                             "type", "strategy", "found_by", "title"], ad_rows, gz=False)
    ok = [r for r in series if r["status"] == "ok"]
    lines = [f"H0 feasibility, run {now}", f"series read: {len(ok)} of {len(series)} (errors: {len(series) - len(ok)}); human samples: {sum(r['n_human_read'] for r in ok)}",
             f"series with a smoking field: {sum(1 for r in ok if r['smoking_keys'])}",
             f"series x tissue with >= 2 current and >= 2 non/never smokers: brain {sum(r[0] == 'brain' for r in sm_rows)}, blood {sum(r[0] == 'blood' for r in sm_rows)}",
             f"  of these with >= 20 per group: brain {sum(r[0] == 'brain' and r[9] >= 20 for r in sm_rows)}, blood {sum(r[0] == 'blood' and r[9] >= 20 for r in sm_rows)}",
             f"series x tissue with >= 2 AD and >= 2 controls: brain {sum(r[0] == 'brain' for r in ad_rows)}, blood {sum(r[0] == 'blood' for r in ad_rows)}",
             f"  of these with >= 20 per group: brain {sum(r[0] == 'brain' and r[8] >= 20 for r in ad_rows)}, blood {sum(r[0] == 'blood' and r[8] >= 20 for r in ad_rows)}", "",
             "brain, smoking (largest smaller group first):"]
    lines += [f"  {r[1]} {r[2]} | {r[3][:38]} | current {r[5]}, never {r[6]}, non {r[7]}, former {r[8]}, ever {r[10]} | {r[-1][:60]}" for r in sm_rows if r[0] == "brain"][:40]
    open(HERE + "H0_summary.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[:8]), flush=True)
    print(f"\nWritten: {HERE}H0_streams.tsv, H0_series.tsv.gz ({len(series)} series), H0_samples.tsv.gz ({len(samples)} rows), H0_cells.tsv.gz, H0_fields.tsv.gz, H0_gate_smoking.tsv ({len(sm_rows)} rows), "
          f"H0_gate_AD.tsv ({len(ad_rows)} rows), H0_summary.txt")


if __name__ == "__main__":
    sys.exit(main())
