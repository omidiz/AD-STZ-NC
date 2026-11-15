import gzip, sys, os, re, tarfile, glob
root=sys.argv[1]
for rec in sorted(os.listdir(root)):
    print("\n#####", rec)
    for p in sorted(glob.glob(os.path.join(root,rec,"*"))):
        b=os.path.basename(p)
        if "series_matrix" in b:
            keep={}
            for l in gzip.open(p,"rt",errors="replace"):
                if l.startswith(("!Sample_title","!Sample_source_name_ch1","!Sample_characteristics_ch1","!Sample_geo_accession","!Sample_description","!Sample_platform_id")):
                    v=[x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
                    print(f"  M {l.split()[0][8:22]:<20} n={len(v)}  ", " | ".join(v[:4])[:150], " ...", " | ".join(v[-2:])[:90])
            continue
        print("  F", b, os.path.getsize(p))
        try:
            if p.endswith(".tar"):
                with tarfile.open(p) as t:
                    n=t.getnames(); print("     ", len(n), n[:6])
            elif re.search(r"\.xlsx$",p):
                import openpyxl
                wb=openpyxl.load_workbook(p,read_only=True)
                for ws in wb.worksheets[:4]:
                    print("     sheet", ws.title, ws.max_row, ws.max_column)
                    for r in ws.iter_rows(max_row=3,values_only=True):
                        print("       ", "\t".join("" if c is None else str(c) for c in r[:40])[:420])
            else:
                with gzip.open(p,"rt",errors="replace") as h:
                    for i in range(3): print("     ", h.readline().rstrip("\n")[:420])
                with gzip.open(p,"rt",errors="replace") as h: print("      rows:", sum(1 for _ in h))
        except Exception as e: print("     ERR", e)
