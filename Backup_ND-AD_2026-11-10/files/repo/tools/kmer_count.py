import sys,gzip,zlib,collections
fa,files=sys.argv[1],sys.argv[2:]
K=25
comp=str.maketrans("ACGT","TGCA")
idx={}
name=None;seqs={}
for l in open(fa):
    l=l.strip()
    if l.startswith(">"): name=l[1:]; seqs[name]=""
    elif name: seqs[name]+=l.upper()
for g,s in seqs.items():
    for ss in (s, s.translate(comp)[::-1]):
        for i in range(len(ss)-K+1):
            k=ss[i:i+K]
            idx[k]=g if idx.get(k,g)==g else None   # drop shared k-mers
genes=list(seqs)
print("sample\treads\t"+"\t".join(genes))
for f in files:
    d=zlib.decompressobj(31); data=b""; 
    raw=open(f,"rb").read()
    try: data=d.decompress(raw)
    except Exception: pass
    lines=data.decode(errors="ignore").split("\n")
    c=collections.Counter(); n=0
    for i in range(1,len(lines)-3,4):
        r=lines[i]; n+=1
        hits=collections.Counter(idx.get(r[j:j+K]) for j in range(0,len(r)-K+1,6))
        hits.pop(None,None)
        if hits:
            g,v=hits.most_common(1)[0]
            if v>=2: c[g]+=1
    print(f.split("/")[-1].split(".")[0]+"\t"+str(n)+"\t"+"\t".join("%.1f"%(c[g]/n*1e6) for g in genes))
