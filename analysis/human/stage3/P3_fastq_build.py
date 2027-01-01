"""P3 batch 3: the FASTQ work table (short metadata step, run in the session). For each FASTQ record: the ENA runs of its
human samples, grouped by sample, with the FASTQ URLs and sizes -> P3_fastq_samples.tsv (one row per sample; all runs of a
sample are quantified together). A record without a GEO series gets a GEO-like series matrix built from its BioSamples
(NCBI efetch), in meta/<id>_series_matrix.txt.gz, so that P3_preprocess.R reads it as a GEO record.
Usage: python3 -I P3_fastq_build.py"""
import csv, gzip, io, os, re, time, urllib.request, xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
UA = {"User-Agent": "research-script"}
# record, ENA project, sample filter on the ENA sample title (regex; "" = all), note
RECORDS = [
    ("PRJNA949611", "PRJNA949611", "", "whole blood RNA-seq, no GEO record (Case Western)"),
    ("GSE102556", "PRJNA398031", r"dlPFC BA8/9", "DLPFC (BA8/9) only; the other five regions are not primary (NAc: secondary, later)"),
    ("GSE248417", "PRJNA1043721", "", "whole blood, AD and controls"),
    ("GSE307931", "PRJNA1327844", "", "whole blood; the GEO files are TPM only"),
    # round 3 (Tier B, 2027-01-01): mRNA FASTQ records. Not here: GSE185101 (its BioProject holds colon-cell ncRNA-seq, not the
    # PBMC of the stage-2 cell: metadata to re-check), GSE218203 (BRAINcode laser-captured neuron types: tier C), GSE222007
    # (2.3 TB, 19 G read pairs for 40 samples: its deposited normalised matrix is used instead, FLAG FPKM-ONLY)
    ("GSE104704", "PRJNA413568", "", "Tier B: temporal cortex"),
    ("GSE113524", "PRJNA451437", "", "Tier B: olfactory bulb"),
    ("GSE243743", "PRJNA1019745", "", "Tier B: neutrophils (4 runs per sample)"),
]
FIELDS = "run_accession,sample_accession,sample_alias,sample_title,experiment_title,library_layout,read_count,fastq_bytes,fastq_ftp,fastq_md5,scientific_name"


def get(url):
    for k in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=180) as h:
                return h.read()
        except Exception as e:
            print(f"  retry {k + 1} {url[:90]}: {e}"); time.sleep(5 * (k + 1))
    raise SystemExit(f"FAILED {url}")


rows = []
for rec, prj, flt, note in RECORDS:
    t = get(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={prj}&result=read_run&fields={FIELDS}&format=tsv").decode()
    runs = [r for r in csv.DictReader(io.StringIO(t), delimiter="\t") if r["scientific_name"] == "Homo sapiens"]
    runs = [r for r in runs if not flt or re.search(flt, r["sample_title"])]
    by = {}
    for r in runs:
        by.setdefault(r["sample_accession"], []).append(r)
    for s, rr in by.items():
        g = re.search(r"GSM[0-9]+", rr[0]["experiment_title"] + " " + rr[0]["sample_alias"])
        key = g.group(0) if g else s  # the GSM for a GEO record, else the BioSample
        r1 = [u for r in rr for u in r["fastq_ftp"].split(";") if re.search(r"_1\.fastq\.gz$", u)]
        r2 = [u for r in rr for u in r["fastq_ftp"].split(";") if re.search(r"_2\.fastq\.gz$", u)]
        se = [u for r in rr for u in r["fastq_ftp"].split(";") if u and not re.search(r"_[12]\.fastq\.gz$", u)]
        md5 = {u: m for r in rr for u, m in zip(r["fastq_ftp"].split(";"), r["fastq_md5"].split(";"))}
        paired = bool(r1) and len(r1) == len(r2)
        fq1, fq2 = (r1, r2) if paired else (se or r1, [])
        rows.append({"record": rec, "sample": key, "biosample": s, "runs": ";".join(r["run_accession"] for r in rr),
                     "layout": "PAIRED" if paired else "SINGLE", "read_pairs": sum(int(r["read_count"] or 0) for r in rr),
                     "bytes": sum(int(b) for r in rr for b in r["fastq_bytes"].split(";") if b),
                     "fq1": ";".join(fq1), "fq2": ";".join(fq2), "md5_1": ";".join(md5.get(u, "") for u in fq1),
                     "md5_2": ";".join(md5.get(u, "") for u in fq2), "title": rr[0]["sample_title"]})
    print(f"{rec}: {len(by)} samples, {len(runs)} runs, {sum(r['bytes'] for r in rows if r['record'] == rec) / 1e9:.0f} GB")

with open(os.path.join(HERE, "P3_fastq_samples.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(f"total: {len(rows)} samples, {sum(r['bytes'] for r in rows) / 1e12:.2f} TB, {sum(r['read_pairs'] for r in rows) / 1e9:.1f} G read pairs")

# BioSample attributes -> series matrix for the records without GEO
os.makedirs(os.path.join(HERE, "meta"), exist_ok=True)
for rec in [r[0] for r in RECORDS if not r[0].startswith("GSE")]:
    acc = [r["biosample"] for r in rows if r["record"] == rec]
    smp = {}
    for i in range(0, len(acc), 100):
        x = ET.fromstring(get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=" + ",".join(acc[i:i + 100])))
        for b in x.iter("BioSample"):
            a = b.get("accession"); t = b.findtext("Description/Title") or ""
            at = [(e.get("harmonized_name") or e.get("attribute_name"), (e.text or "").strip()) for e in b.iter("Attribute")]
            smp[a] = (t, at)
        time.sleep(0.5)
    names = sorted({n for _, at in smp.values() for n, _ in at})
    q = lambda k, v: "!Sample_" + k + "\t" + "\t".join('"' + x.replace('"', "'") + '"' for x in v)
    lines = [f'!Series_geo_accession\t"{rec}"', q("title", [smp[a][0] or a for a in acc]), q("geo_accession", acc),
             q("platform_id", ["RNA-seq"] * len(acc)), q("source_name_ch1", [dict(smp[a][1]).get("tissue", "") for a in acc]),
             q("description", [r["runs"] for r in rows if r["record"] == rec])]
    for n in names:
        lines.append(q("characteristics_ch1", [f"{n}: {dict(smp[a][1]).get(n, '')}" for a in acc]))
    with gzip.open(os.path.join(HERE, "meta", f"{rec}_series_matrix.txt.gz"), "wt") as g:
        g.write("\n".join(lines) + "\n")
    print(f"{rec}: series matrix from {len(smp)} BioSamples, {len(names)} attributes: {names[:12]}")
