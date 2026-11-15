import sys, openpyxl
for f in sys.argv[1:]:
    wb=openpyxl.load_workbook(f,read_only=True,data_only=True)
    print("=====",f.split("/")[-1],[ (w.title,w.max_row,w.max_column) for w in wb.worksheets])
    for ws in wb.worksheets:
        print("--",ws.title)
        for i,r in enumerate(ws.iter_rows(values_only=True)):
            if i<4 or (ws.title.lower().startswith(("sample","run","exp")) and i<60):
                print("  ","|".join("" if c is None else str(c)[:38] for c in r[:26])[:520])
