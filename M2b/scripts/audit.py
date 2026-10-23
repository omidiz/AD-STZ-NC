import openpyxl,sys,re,collections
wb=openpyxl.load_workbook(sys.argv[1],data_only=True)
ws=wb['Candidate_Datasets']
rows=[r for r in ws.iter_rows(values_only=True) if any(r)]
h=rows[0]; D=[dict(zip(h,r)) for r in rows[1:]]
print('n rows',len(D))
ids=[d['GSE_ID'] for d in D if d['GSE_ID']]
print('dup IDs',[k for k,v in collections.Counter(ids).items() if v>1])
print('empty ID rows',[i+1 for i,d in enumerate(D) if not d['GSE_ID']].__len__())
dois=collections.Counter(d['Publication_DOI'] for d in D if d['Publication_DOI'])
print('dup DOIs',[(k,[i+1 for i,d in enumerate(D) if d['Publication_DOI']==k]) for k,v in dois.items() if v>1])
# short odd values
for i,d in enumerate(D):
    for k in ['Data_Availability','N_Control','N_Exposed','Sex']:
        v=d[k]
        if v is not None and len(str(v))<3: print('short',i+1,d['GSE_ID'],k,repr(v))
    if d['Audit_Notes'] in (None,'None'): pass
st=collections.Counter(re.split(r' - |;',str(d['Preliminary_Status']))[0].strip() for d in D)
print(st)
# rows hippocampus
for i,d in enumerate(D):
    t=str(d['Tissue']).lower()
    if 'hippoc' in t: print('HIP',i+1,d['GSE_ID'],'|',str(d['Preliminary_Status'])[:80])
# pubmed sheet
ws2=wb['M2a_PubMed_89']; r2=[r for r in ws2.iter_rows(values_only=True) if any(r)]
h2=r2[0]; P=[dict(zip(h2,r)) for r in r2[1:]]
print('pubmed items',len(P))
pm=collections.Counter(str(p['PMID']) for p in P); print('dup pmid',[k for k,v in pm.items() if v>1])
# inventory row references
for p in P:
    ir=p['Inventory_Rows']
    if ir is None: print('no inv row',p['Item_No'],p['PMID'],str(p['Preliminary_Status'])[:60]); continue
    for x in re.findall(r'\d+',str(ir)):
        x=int(x)
        # row numbers may be excel rows
        if x-1<=len(D) and x>=2:
            d=D[x-2]
            if str(p['PMID']) not in (str(d['Notes'])+str(d['GSE_ID'])+str(d['Audit_Notes'])):
                print('MISMATCH item',p['Item_No'],p['PMID'],'-> excel row',x,d['GSE_ID'],str(d['Exposure'])[:40])
        else: print('bad ref',p['Item_No'],ir)
