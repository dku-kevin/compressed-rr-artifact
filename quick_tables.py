"""Standard-library check of the prior, fixed tables, permutations and one-report gains.

Run python -IB quick_tables.py. Python >= 3.11. The full driver separately
recomputes all degree-14 information intervals for the ten-domain prior.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from math import floor, ceil
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions are required.")
ROOT=Path(__file__).resolve().parent
LAYOUT=ROOT/"relabel/data"
sys.path.insert(0,str(ROOT/"relabel"))
import verify as v
import top2


def read(name):
    return json.loads((ROOT/name).read_bytes())


def check_prior():
    raw=read("data/traffic.json")
    remap=read("data/literal_sources.json")
    assert raw["taken_at"]=="2026-11-29T02:08:50.106Z" and len(raw["data"])==20
    assert sum(int(r["visits"]) for r in raw["data"])==1811092538
    labels=Counter()
    for r in raw["data"]:
        k=r["session_source_medium"].split(" / ")[0]
        if k in remap:
            labels[remap[k]]+=int(r["visits"])
    assert sum(k!=r for k,r in remap.items())==6
    assert labels=={r["domain"]:r["count"] for r in read("data/hosts.json")["strict"]["domains"]}
    assert len(labels)==10 and sum(labels.values())==74850441


def fixed(stats,tickets,den):
    # Evaluate a quadratic lower witness and a tangent upper bound from
    # independent per-edge integer projections, using common denominator den.
    assert all(w>0 for w in tickets.values()) and sum(tickets.values())<=den
    vertices=[[0]*32 for _ in range(128)]
    energy=lo=hi=0
    for (i,j),w in tickets.items():
        a,b,l,r,res=stats[i,j]
        lo+=w*a
        hi+=w*b
        energy+=w*w*res
        for t in range(32):
            vertices[i][t]+=w*l[t]
            vertices[j][t]+=w*r[t]
    energy+=sum(z*z for row in vertices for z in row)
    S=32**3*v.unit**2
    variance=F(energy,S*den**2)
    lo=F(lo,den*v.Q)-variance/(2*v.L**2*v.l2)
    curv=1/(2*v.H**2*v.h2)
    hi=F(hi,den*v.Q)-curv*variance
    grad=F(0)
    for (i,j),(a,b,l,r,res) in stats.items():
        cov=tickets.get((i,j),0)*res
        cov+=sum(x*y for x,y in zip(vertices[i],l))
        cov+=sum(x*y for x,y in zip(vertices[j],r))
        grad=max(grad,F(b,v.Q)-2*curv*F(cov,S*den))
    return lo,hi,grad+curv*variance,variance


def micro(interval):
    lo,hi=interval
    return f"[{floor(lo*10**10)/10**4:.4f}, {ceil(hi*10**10)/10**4:.4f}]"


def check_table(name):
    raw=(ROOT/f"data/{name}.bin").read_bytes()
    stats=v.compute(raw)
    uni=read(f"expected/{name}_uniform.json")
    worst=read(f"expected/{name}_worst.json")
    assert sha256(raw).hexdigest()==uni["bank_sha256"]==worst["bank_sha256"]
    for tag,den in (("uniform_over_singles_and_pairs",8256),("uniform_over_pairs",8128)):
        lo,hi,_,var=fixed(stats,dict.fromkeys(v.pairs,1),den)
        assert var==F(uni[tag]["marginal_variance"])
        lower,upper=uni[tag]["extra_information"]
        assert F(lower,10**16)<=lo<=hi<=F(upper,10**16)
        print(name,tag,micro((lo,hi)))
    lows=[];highs=[]
    for witness in worst["witnesses"].values():
        weights={(i,j):w for i,j,w in witness["rational_edge_tickets"]}
        lo,_,hi,var=fixed(stats,weights,sum(weights.values()))
        assert var==F(witness["marginal_variance"])
        lows.append(lo)
        highs.append(hi)
    lb,ub=worst["worst_prior"]
    assert F(lb,10**16)<=max(lows)<=min(highs)<=F(ub,10**16)
    print(name,"worst",micro((max(lows),min(highs))))
    entries=read("relabel/tight.json")[name]
    for op,m in (("xor",32),("cycle",16),("cycle",32),("cycle",64)):
        path=ROOT/"data/coordinate_permutation.bin" if op=="xor" else LAYOUT/f"cycle_{name}_{m}.bin"
        parts=dict(v.orbits(list(path.read_bytes()),op,m))
        bounds=v.check(entries[op+str(m)],stats,parts)
        item=entries[op+str(m)]
        assert item["lower"]<=bounds[0]<=bounds[1]<=item["upper"]
        print(name,op,m,[item["lower"],item["upper"]],"trillionths of a bit")


def opposite(x,y):
    a,b=x["excess"],y["excess"]
    assert a[1]<b[0] or b[1]<a[0]
    u,v=F(x["gain_per_million"]),F(y["gain_per_million"])
    assert u!=v
    return (a[1]<b[0]) != (u<v)


def common(name,rows,native):
    # The quick check uses archived information bounds. The full driver
    # recomputes these and every conditional result by moment expansion.
    reports=read(f"expected/common_{name}.json")["results"]
    assert set(reports)=={"xor32","cycle16","cycle32","cycle64"}
    for label,entry in reports.items():
        list_gain=(F(rows[label]["top2"])-F(native))*10**6
        parts=entry["by_cohort"]
        assert [i["cohort"] for i in parts]==list(range(32))
        assert sum(F(i["gain_per_million"]) for i in parts)==32*list_gain
        assert F(entry["gain_per_million"])==list_gain
        lo,hi=entry["excess"]
        # The two averages are rounded independently, before and after pooling.
        assert lo<=hi
        for k,b in enumerate((lo,hi)):
            assert abs(sum(i["excess"][k] for i in parts)-32*b)<32
        print(name,label,f"archived excess [{lo/10**6:.6f}, {hi/10**6:.6f}] microbits",
              f"recomputed list gain {float(list_gain):.6f} per million")
    x,y=reports["xor32"],reports["cycle32"]
    count=sum(opposite(i,j) for i,j in zip(x["by_cohort"],y["by_cohort"]))
    assert count==dict(baseline=16,mean=12,capped=13)[name]
    assert opposite(x,y)==(name=="baseline")
    print(name,count,"cohort reversals, aggregate reversal:",opposite(x,y))


if __name__=="__main__":
    for line in (ROOT/"SHA256SUMS").read_text().splitlines():
        h,f=line.split("  ",1)
        assert sha256((ROOT/f).read_bytes()).hexdigest()==h,f
    check_prior()
    for name in ("baseline","mean","capped"):
        check_table(name)
    actual=top2.run(ROOT,LAYOUT)
    ref=read("relabel/top2.json")
    assert F(actual["native_top2"])==F(ref["native_top2"])==F(read("expected/single.json")["exact_native"])
    for name,rows in actual["banks"].items():
        common(name,rows,actual["native_top2"])
        for label,row in rows.items():
            assert row["top2"]==ref["banks"][name][label]["top2"]
    print("PASS: prior, fixed and relabeled bounds, one-report list decisions.")
