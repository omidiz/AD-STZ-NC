import openpyxl,sys,re
wb=openpyxl.load_workbook(sys.argv[1],data_only=True)
ws=wb['Candidate_Datasets']; rows=[r for r in ws.iter_rows(values_only=True) if any(r)]
h=rows[0]; D=[dict(zip(h,r)) for r in rows[1:]]
txt=[' '.join(str(v) for v in d.values()) for d in D]
ws2=wb['M2a_PubMed_89']; r2=[r for r in ws2.iter_rows(values_only=True) if any(r)]
P=[dict(zip(r2[0],r)) for r in r2[1:]]
ok=0;bad=[];missing=[]
for p in P:
    pm=str(p['PMID']); found=[i+2 for i,t in enumerate(txt) if re.search(r'\b'+pm+r'\b',t)]
    claimed=[int(x) for x in re.findall(r'\d+',str(p['Inventory_Rows'] or ''))]
    if not found: missing.append((p['Item_No'],pm,str(p['Preliminary_Status'])[:70]))
    elif set(claimed)&set(found): ok+=1
    else: bad.append((p['Item_No'],pm,claimed,found))
print('ok',ok,'bad',len(bad),'missing',len(missing))
for b in bad[:100]: print('BAD',b)
for m in missing: print('MISSING',m)
print([ (p['Item_No'],p['Duplicate_Of_Item']) for p in P if p['Duplicate_Of_Item']])
