import json, sys, collections
f=sys.argv[1]; c=collections.Counter(); first=last=None; nu=na=0; ex=[]
for l in open(f):
    try: d=json.loads(l)
    except Exception: c["bad"]+=1; continue
    t=d.get("type"); c[t]+=1
    ts=d.get("timestamp"); 
    if ts: first=first or ts; last=ts
    if t=="user":
        m=d.get("message",{}); ct=m.get("content")
        if isinstance(ct,str):
            nu+=1
            if len(ex)<3: ex.append((ts, d.get("isMeta"), d.get("isCompactSummary"), ct[:80]))
        else:
            kinds=[b.get("type") for b in ct]; c["user:"+",".join(sorted(set(kinds)))]+=1
    if t=="assistant":
        for b in d.get("message",{}).get("content",[]): c["asst:"+b.get("type","")]+=1
print(c); print(first,last,nu); print(ex); print(list(d.keys()))
