import csv, io, statistics
from collections import defaultdict
import os
_here = os.path.dirname(os.path.abspath(__file__))
_sib  = os.path.join(_here, "..", "R1-2b")          # the chain, inside this repo
_alt  = os.path.join(os.environ.get("NMD_PROJ",
        os.path.join(os.path.expanduser("~"), "Desktop", "claude NMD")), "r12b_data")
HERE  = _sib if os.path.exists(os.path.join(_sib, "r12b_spec.csv")) else _alt
CTS = ["AT2","LAE","FB","MV"]; med = statistics.median
rows = list(csv.DictReader(io.open(os.path.join(HERE, "r12b_spec.csv"), encoding="utf8")))
cell = defaultdict(list)
for r in rows:
    if r["gene_cpm"] != "":
        cell[(r["home"], r["ct"], r["treatment"])].append(float(r["gene_cpm"]))
def rep(lbl, p, m):
    print("  %-50s %%: %5.1f-%5.1f   CPM: %6.2f-%7.2f  (n=%d)"
          % (lbl, min(p), max(p), min(m), max(m), len(p)))
print("TARGET (main text):                                %:  87.0- 99.0   CPM:  10.00- 100.00\n")
def agg(keyfn, incl_home, lbl):
    g = defaultdict(list)
    for (h,c,t), v in cell.items():
        if not incl_home and h == c: continue
        g[keyfn(h,c,t)].extend(v)
    p = [100*sum(1 for x in v if x>0)/len(v) for v in g.values()]
    m = [med(v) for v in g.values()]
    rep(lbl, p, m)
for incl in (False, True):
    tag = "INCL home" if incl else "excl home"
    agg(lambda h,c,t:(h,c,t), incl, f"home x measured-in x treatment  [{tag}]")
    agg(lambda h,c,t:(c,t),   incl, f"measured-in x treatment         [{tag}]")
    agg(lambda h,c,t:(c,),    incl, f"measured-in only                [{tag}]")
    agg(lambda h,c,t:(h,t),   incl, f"home x treatment                [{tag}]")
    agg(lambda h,c,t:(h,),    incl, f"home only                       [{tag}]")
    print()
