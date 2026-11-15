import sys, warnings, pandas as pd
warnings.simplefilter("ignore")
pd.set_option("display.width",300); pd.set_option("display.max_colwidth",60); pd.set_option("display.max_columns",40); pd.set_option("display.max_rows",80)
for f in sys.argv[1:]:
    X=pd.read_excel(f,sheet_name=None,dtype=str)
    print("=====",f.split("/")[-1],{k:v.shape for k,v in X.items()})
    for k,v in X.items():
        v=v.dropna(axis=1,how="all")
        keep=[c for c in v.columns if v[c].nunique()>1 or k=="Run"]
        print("--",k,"constant:",{c:str(v[c].iloc[0])[:50] for c in v.columns if c not in keep and len(v)}) 
        print(v[keep].head(40).to_string(index=False)[:6000])
