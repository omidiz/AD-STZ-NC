import gzip, sys, tarfile, io, pandas as pd
root=sys.argv[1]
for rec in ("GSE138382","GSE129053"):
    t=tarfile.open(f"{root}/{rec}/{rec}_RAW.tar"); m=t.getmembers()[0]
    txt=gzip.decompress(t.extractfile(m).read()).decode("latin1").splitlines()
    print("####",rec,m.name,len(txt)); 
    hdr=[i for i,l in enumerate(txt[:80]) if l.startswith('"Block"') or l.startswith("Block")][0]
    for l in txt[:hdr][:35]: print("   ",l[:140])
    print("   COLS", txt[hdr][:600]); 
    for l in txt[hdr+1:hdr+4]: print("   ",l[:300])
    df=pd.read_csv(io.StringIO("\n".join(txt[hdr:])),sep="\t")
    nm=df["Name"].astype(str); print("   names:", nm.nunique(), nm[nm.str.contains("miR|let")].head(8).tolist(), "n miR:", nm.str.contains("miR|let").sum(), nm.str[:4].value_counts().head(8).to_dict())
t=tarfile.open(f"{root}/GSE271276/GSE271276_RAW.tar"); m=t.getmembers()[0]
txt=gzip.decompress(t.extractfile(m).read()).decode().splitlines(); print("#### RCC",m.name,len(txt)); print("\n".join(txt[:32])); 
import collections; print(collections.Counter(l.split(",")[0] for l in txt if "," in l).most_common(10))
x=pd.read_csv(f"{root}/GSE333358/GSE333358_ncRNA_brain.csv.gz"); g=x.gene.astype(str)
print("#### GSE333358", len(x), g.str.contains("^Mir|miR",regex=True).sum(), g[g.str.contains("^Mir|miR",regex=True)].head(12).tolist(), g.str.extract(r"^([A-Za-z_]+)")[0].value_counts().head(12).to_dict())
x=pd.read_csv(f"{root}/GSE107962/GSE107962_non-normalized.txt.gz",sep="\t"); r=x.Row_ID.astype(str)
print("#### GSE107962", x.shape, r.str.contains("mmu-").sum(), r[~r.str.contains("mmu-")].head(10).tolist(), x.ID_REF.is_unique, r.nunique())
