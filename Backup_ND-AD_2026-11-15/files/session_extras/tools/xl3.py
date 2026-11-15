import sys, warnings, pandas as pd
warnings.simplefilter("ignore")
pd.set_option("display.width",250); pd.set_option("display.max_colwidth",70); pd.set_option("display.max_columns",40)
X=pd.read_excel(sys.argv[1],sheet_name=None,dtype=str)
print({k:v.shape for k,v in X.items()})
s=X["Sample"].dropna(axis=1,how="all"); print({c:str(s[c].iloc[0])[:90] for c in s.columns if s[c].nunique()==1})
print(s[[c for c in s.columns if s[c].nunique()>1]].to_string(index=False))
e=X["Experiment"].dropna(axis=1,how="all"); print({c:str(e[c].iloc[0])[:60] for c in e.columns if e[c].nunique()==1})
r=X["Run"].dropna(axis=1,how="all"); print(list(r.columns)); print(r.iloc[:2].T.to_string()[:1800])
