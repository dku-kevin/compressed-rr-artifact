"""Self-contained outward-rounded information certificates. Python >=3.11, no dependencies.
Run without -O so the integrity and identity checks remain active. No network required.
"""
from fractions import Fraction as F
from pathlib import Path
from math import ceil, floor, lcm
from itertools import combinations
from collections import Counter
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"


def layouts(name):
    for m in (1, 2, 4, 8, 16, 32, 64, 128):
        yield "xor", m, DATA / "coordinate_permutation.bin"
    for m in (16, 32, 64):
        yield "cycle", m, HERE / "data" / f"cycle_{name}_{m}.bin"
        if name == "mean":
            yield "alternate", m, HERE / "data" / f"alternate_mean_{m}.bin"



N, M, T = 128, 32, 10**21
P, H, L = F(19,32), F(21,19), F(11,13)
EDGES = list(combinations(range(N), 2))
def interval(x):
    # ln(x) via arctanh with an absolute geometric tail estimate.
    a = (x-1)/(x+1)
    assert abs(a) <= F(1,3)
    s = sum(2*a**j/j for j in range(1,63,2))
    tail = 2*abs(a)**63/(63*(1-a*a))
    return s-tail, s+tail
lo2, hi2 = interval(F(2))
correction, low, high = {}, {}, {}
for k in range(6,18):
    u = F(k,M)
    c = (1-u*H**2-(1-2*P+u)*L**2)/(2*(P-u))
    assert L**2 <= c <= H**2
    correction[k] = c-H*L
    box = [2*(P-u)*c*a/b for a in interval(c/(H*L)) for b in (lo2,hi2)]
    low[k], high[k] = floor(T*min(box)), ceil(T*max(box))
D = lcm(*(w.denominator for w in correction.values()))
weights = {k: int(D*w) for k,w in correction.items()}

def bank_data(name):
    raw = (DATA/(name+'.bin')).read_bytes()
    assert len(raw)==512
    words = [int.from_bytes(raw[j:j+4],'little') for j in range(0,len(raw),4)]
    assert all(w.bit_count()==19 for w in words)
    rot = [[((w>>i)|(w<<(32-i)))&0xffffffff for i in range(32)] for w in words]
    hist, costs, overlaps = Counter(), {}, {}
    for e in EDGES:
        i,j = e
        v = [(words[i]&r).bit_count() for r in rot[j]]
        assert len(v)==32 and min(v)>=6 and max(v)<=17 and sum(v)==361
        hist.update(v)
        overlaps[e] = v
        costs[e] = sum(low[z] for z in v), sum(high[z] for z in v)
    return words, costs, overlaps, dict(sorted(hist.items())), sha256(raw).hexdigest()

def variance(edges, words, ovs):
    # Independent phases at vertices. Nonincident edges have zero covariance.
    # Work in integer units 1/D; edge table (a,b) has phase difference b-a.
    vertices, sq, norms = {}, 0, 0
    for i,j in edges:
        a,b = words[i],words[j]
        left,right = [0]*M,[0]*M
        for d,k in enumerate(ovs[i,j]):
            w = weights[k]
            mixed = a ^ (((b>>d)|(b<<(M-d))) & 0xffffffff)
            assert mixed.bit_count()==2*(19-k)
            sq += mixed.bit_count()*w*w
            while mixed:
                x = (mixed & -mixed).bit_length()-1
                mixed &= mixed-1
                left[x] += w
                right[(x+d)%M] += w
        for i0,vec in ((i,left),(j,right)):
            assert sum(vec)==0
            norms += sum(x*x for x in vec)
            v = vertices.setdefault(i0,[0]*M)
            for a0,x in enumerate(vec): v[a0]+=x
    diag = sq*M-norms
    assert diag>=0
    return F(diag+sum(x*x for v in vertices.values() for x in v),M**3*D**2*len(edges)**2)

def group(pi,m,op):
    assert sorted(pi)==list(range(N)) and m>0 and m&(m-1)==0 and N%m==0
    inv = [pi.index(i) for i in range(N)]
    def f(a,r):
        return a^r if op=="xor" else (a//m)*m+(a+r)%m
    perms = [[pi[f(a,r)] for a in inv] for r in range(m)]
    assert all(sorted(p)==list(range(N)) for p in perms)
    assert all(perms[i][perms[1%m][a]] == perms[(i^1)%m if op=="xor" else (i+1)%m][a] for i in range(m) for a in range(N))
    todo=set(EDGES)
    for i,j in EDGES:
        if (i,j) not in todo: continue
        cnt=Counter(tuple(sorted((p[i],p[j]))) for p in perms)
        assert len(set(cnt.values()))==1 and set(cnt)<=todo
        todo.difference_update(cnt)
        yield sorted(cnt)
    assert not todo

def bounds(edges,costs):
    return tuple(F(sum(costs[e][j] for e in edges), len(edges)*M*T) for j in (0,1))
def main():
    """Enclose each reported interval between independent single-orbit bounds."""
    if not __debug__:
        raise RuntimeError("enable assertions")
    cert = json.loads((HERE / "tight.json").read_bytes())
    checked = 0
    for name in ("baseline", "mean", "capped"):
        words, costs, overlaps, hist, digest = bank_data(name)
        expected = json.loads((HERE.parent / "expected" / f"{name}_uniform.json").read_bytes())
        assert digest == expected["bank_sha256"]
        assert hist == {int(k): v for k, v in expected["intersection_hist"].items()}
        var = variance(EDGES, words, overlaps)
        assert var == F(expected["uniform_over_pairs"]["marginal_variance"])
        uniform = bounds(EDGES, costs)[0] - var/(2*L**2*lo2)
        for op, m, path in layouts(name):
            parts = list(group(list(path.read_bytes()), m, op))
            orbit = max(parts, key=lambda e: bounds(e, costs)[1])
            lower, upper = bounds(orbit, costs)
            lower -= variance(orbit, words, overlaps)/(2*L**2*lo2)
            row = cert[name][op+str(m)]
            assert len(parts) == row["orbit_count"]
            assert floor(max(lower,uniform)*10**12) <= row["lower"] <= row["upper"] <= ceil(upper*10**12)
            checked += 1
    assert checked == 36
    print(json.dumps({"checked": checked}))


if __name__ == "__main__":
    main()
