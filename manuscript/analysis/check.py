"""Recalculate the paired exon changes in the FN1 skin repair study. Python 3.10+."""
from collections import defaultdict
from csv import DictReader
from math import isclose, log2
from pathlib import Path
from statistics import mean

data = Path(__file__).resolve().parents[1] / "source_data"

def rows(name):
    with (data / (name + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        return list(DictReader(stream))

def equal(x, y):
    if not isclose(float(x), float(y), rel_tol=0, abs_tol=1e-7):
        raise ValueError(f"{x} disagrees with {y}")

def inclusion(c):
    l, r, s = c
    return 50 * (l / (l + s) + r / (r + s))

def support(c):
    l, r, s = c
    return min(l, r) + s

def log_odds(c):
    l, r, s = c
    return (log2((l + .5)/(s + .5)) + log2((r + .5)/(s + .5))) / 2

def bounds(a, b):
    # All possible fractions containing EDA without EDB, in percent.
    return max(0, a-b), min(a, 100-b)

def main():
    if not __debug__:
        raise SystemExit("Enable assertions by running without -O.")
    cohorts = defaultdict(lambda: defaultdict(dict))
    for row in rows("junction_counts"):
        key = row["study"], row["series"]
        pair = row["stage"], row["event"]
        specimen = cohorts[key][row["pid"]]
        assert pair not in specimen
        specimen[pair] = tuple(int(row[x]) for x in ["left","right","skip"])
    contrasts = rows("F5_exon_contrasts")
    details = {(r["study"],r["tier"],r["pid"],r["pre"],r["post"]):r for r in contrasts}
    assert len(details) == len(contrasts) == 53
    early = cohorts["GSE174661", "all"]
    assert len(early) == 5
    for exon in ("EDA","EDB"):
        print(exon, "mean inclusion (%)")
        for stage in ("Skin","Wound1","Wound7"):
            print(stage, round(mean(inclusion(s[stage,exon]) for s in early.values()), 2))
    print("study series reference test | eligible EDA pairs, mean gain | eligible for both, mean EDA, mean EDB, EDB minus EDA")
    for (study,series),people in cohorts.items():
        name = {"GSE174661":"new", "GSE178411":"burn"}.get(study,study)
        visits = {"new":[("Skin","Wound1"),("Skin","Wound7"),("Wound1","Wound7")],
                  "burn":[("Normal","Wound")],"GSE113619":[("Skin","Day42")]}
        for v,w in visits[name]:
            eligible,paired,limits = [],[],[]
            for person,c in people.items():
                values = [c[time,g] for time in (v,w) for g in ("EDA","EDB")]
                a,b,x,y = map(inclusion,values)
                if min(map(support,values[::2])) >= 10:
                    eligible.append(x-a)
                if min(map(support,values)) < 10:
                    continue
                pre = "Baseline" if study=="GSE113619" else v
                row = details.pop((name,series,person,pre,w))
                da,db = x-a,y-b
                equal(da,row["EDA"])
                equal(db,row["EDB"])
                equal(db-da,row["points"])
                u,t,h,j = map(log_odds,values)
                equal((j-t)-(h-u),row["stabilised"])
                paired.append((da,db))
                l,r = bounds(a,b)
                z,k = bounds(x,y)
                limits.append((z-r,k-l))
            a,b = map(mean,zip(*paired))
            print(study,series,v,w,"|",len(eligible),round(mean(eligible),2),"|",len(paired),round(a,2),round(b,2),round(b-a,2))
            matches = [r for r in rows("F6b_change_ranges") if r["study"]==study and r["series"]==series
                       and r["pre"]==v and r["post"]==w and r["rule"]=="average"]
            assert len(matches)==1
            for number,k in zip(map(mean,zip(*limits)),("lower","upper")):
                equal(number,matches[0][k])
    assert not details
    for r in rows("S4_timing"):
        c = early[r["pid"]]
        a,m,x = [inclusion(c[stage,"EDA"]) for stage in ("Skin","Wound1","Wound7")]
        b,n,y = [inclusion(c[stage,"EDB"]) for stage in ("Skin","Wound1","Wound7")]
        predicted = b+(y-b)*(m-a)/(x-a)
        equal(predicted,r["predicted_EDB"])
        equal(n-predicted,r["excess_EDB"])
    for visit in ("Wound1","Wound7"):
        q = [r for r in rows("F1d_abundance") if r["post"]==visit]
        assert len(q)==5
        # The expression columns already contain log2 fold changes.
        counts = tuple(sum(float(r[key])>0 for r in q) for key in ("fpkm","median_ratio"))
        assert counts == ((2,1) if visit=="Wound1" else (5,5))
        print(visit,"FN1 increases by FPKM and median-of-ratios scaling",*counts)
    events = rows("F3d_events")
    for row in events:
        equal(float(row["S014"])-float(row["S021"]),row["strict_gap"])
    first = max(events,key=lambda r:abs(float(r["strict_gap"])))
    print("Largest absolute gap among",len(events),"events",first["name"],round(float(first["strict_gap"]),2))
    assert len(events)==5344 and first["name"]=="FN1"
    print("All checks passed.")

if __name__ == "__main__":
    main()
