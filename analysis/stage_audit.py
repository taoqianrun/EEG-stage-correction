"""Recreate descriptive energy contrasts and native projection summaries.
Run python stage_audit.py next to stage_terms.csv. Python 3.9+, stdlib only."""
from pathlib import Path
from statistics import mean, median
import csv
def rows():
    with Path(__file__).with_name("stage_terms.csv").open(newline="",encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            yield {k:(v if k in ("method","control","case") else float(v)) for k,v in row.items()}
def audit():
    data = list(rows())
    assert len(data) == 164
    for m in "AB":
        for c in ("shift","ordinary"):
            a = [r for r in data if r["method"]==m and r["control"]==c]
            assert len(a)==len({r["case"] for r in a})==41 and sum(r["events"] for r in a)==957
            assert all(abs(r["P"]+r["R0"]+r["cross"]-r["total"])<1e-9 for r in a)
            assert all(abs(r["total"]-r["P"]-r["net"])<1e-9 for r in a)
            assert all(abs(r["beta_P"]+r["beta_R0"]-r["beta_T"])<1e-9 for r in a)
            pos=[r for r in a if r["R0"]>0]
            assert len(pos)==sum(r["own_R0"]>0 for r in a)
            print(m,c, "participants",len(a),"events",int(sum(r["events"] for r in a)))
            print("own_R0, P, R0, K, T, T-P means",
                  *(f"{mean(r[k] for r in a):.6f}" for k in ("own_R0","P","R0","cross","total","net")))
            x=[r["cross"] for r in a]
            loo=[(sum(x)-v)/(len(x)-1) for v in x]
            print("K median %.6f, range of means omitting one person %.6f to %.6f"%(median(x),min(loo),max(loo)))
            print("T < P among positive R0 contrasts",sum(r["total"]<r["P"] for r in pos),"/",len(pos))
            if c=="shift":
                print("native mean signed projections P, R0, T",
                      *(f"{mean(r[k] for r in a):.6f}" for k in ("beta_P","beta_R0","beta_T")))
                print("|beta_P| > |beta_R0|",sum(abs(r["beta_P"])>abs(r["beta_R0"]) for r in a),"/",len(a))
if __name__=="__main__":
    audit()
