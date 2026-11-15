import gzip, sys, tarfile, io, pandas as pd, openpyxl
root=sys.argv[1]
x=pd.read_csv(f"{root}/GSE213122/GSE213122_A_normCounts.DISE-031.txt.gz",sep="\t")
print("213122", x.miRNA.nunique(), x.miRNA.value_counts().head(6).to_dict(), x[x.miRNA!="noMatch"].miRNA.sample(6,random_state=1).tolist())
t=tarfile.open(f"{root}/GSE271276/GSE271276_RAW.tar"); print([m.name for m in t.getmembers()])
txt=gzip.decompress(t.extractfile(t.getmembers()[0]).read()).decode().splitlines()
print([l for l in txt if l.startswith(("Endogenous","Housekeeping","Positive","SpikeIn"))][:5], [l for l in txt if l.startswith("Endogenous2")][:3],[l for l in txt if l.startswith("Housekeeping")])
x=pd.read_csv(f"{root}/GSE52023/GSE52023_miRNA_matrix_data.txt.gz",sep="\t"); print("52023", x.ID_REF.str[:4].value_counts().to_dict(), x.ID_REF.head(5).tolist())
for r in ("GSE106945","GSE106946"):
    import glob
    ws=openpyxl.load_workbook(glob.glob(f"{root}/{r}/*.xlsx")[0],read_only=True).worksheets[0]
    rows=list(ws.iter_rows(values_only=True)); print(r, len(rows)); [print("   ",rw) for rw in rows[:6]]; print("   ",rows[-1])
x=pd.read_csv(f"{root}/GSE110743/GSE110743_nm.miRNA.mmu.txt.gz",sep="\t",index_col=0); print("110743", x.shape, pd.Series(x.columns).str.extract(r"^(\w+_\w+_\w)_")[0].value_counts().to_dict(), x.values.min(), x.values.max())
x=pd.read_csv(f"{root}/GSE194137/GSE194137_all_counts.txt.gz",sep="\t",index_col=0); print("194137", x.shape, x.index.str[:8].value_counts().head(5).to_dict(), x.dropna().shape)
x=pd.read_csv(f"{root}/GSE89983/GSE89983_metaData_SampleSheet_TPR50_smallRNAseq.txt.gz",sep="\t"); print(x.groupby(["Region","Age","Wt.Tg"]).size().to_string()); print(x.Strain.value_counts().to_dict())
x=pd.read_csv(f"{root}/GSE55589/GSE55589_ALL_MiRNA_expression.txt.gz",sep="\t"); print("55589", x.shape, x.miRNA_ID.is_unique, x.miRNA_ID.nunique())
x=pd.read_csv(f"{root}/GSE132177/GSE132177_miRNA_Readcount_TPM.txt.gz",sep="\t"); print("132177", x.shape, x.iloc[:,0].is_unique, x.iloc[:,0].str[:8].value_counts().head(4).to_dict())
x=pd.read_csv(f"{root}/GSE122663/GSE122663_miRNA_all_counts.csv.gz"); print("122663", x.shape, x.miRNA_ID.is_unique)
ws=openpyxl.load_workbook(f"{root}/GSE280738/GSE280738_processed_data_DESeq2_.xlsx",read_only=True).worksheets[0]; rows=list(ws.iter_rows(values_only=True)); print("280738",len(rows),rows[0],rows[1])
