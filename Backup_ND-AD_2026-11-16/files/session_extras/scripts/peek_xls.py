import sys, xlrd
b = xlrd.open_workbook(sys.argv[1], on_demand=True)
for sh in b.sheet_names():
    s = b.sheet_by_name(sh); print("SHEET", sh, s.nrows, s.ncols)
    for i in range(min(6, s.nrows)): print("  ", [str(x)[:40] for x in s.row_values(i)[:20]])
