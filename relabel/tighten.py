"""Rational certificates for all priors using the degenerate two-coordinate energy.
Uses audit.py constants. Output in 1e-12 bits. No dependence on NumPy or C++.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
import json
from audit import D, M, T, EDGES, H, L, hi2, lo2, weights, bank_data, bounds, group, layouts
from collections import defaultdict
R = 10**12
DIV = D**2 * M**3
def edge_stats(words,overlaps):
    # Independent of audit.variance: form the two-coordinate arrays explicitly.
    phase = [[(w>>i)&1 for i in range(M)] for w in words]
    out = {}
    for i,j in EDGES:
        w = [weights[v] for v in overlaps[i,j]]
        arr = [[w[(t-s)%M] if a!=b else 0 for t,b in enumerate(phase[j])] for s,a in enumerate(phase[i])]
        row, col = tuple(map(sum,arr)), tuple(map(sum,zip(*arr)))
        assert sum(row)==sum(col)==0
        residual = M*sum(v*v for line in arr for v in line)-sum(v*v for v in row+col)
        assert residual>0
        out[i,j] = (residual,row,col)
    return out

def make_witness(score,parts,stats,cost):
    # score contains one nonnegative integer per edge in an orbit.
    vertex = defaultdict(lambda:[0]*M)
    den, diag, kl, weights_out = 0,0,0,[]
    for w,orb in zip(score,parts,strict=True):
        if w<=0: continue
        weights_out.append([*orb[0],w])
        for i,j in orb:
            d,l,r = stats[i,j]
            diag += d*w*w
            den += w
            kl += cost[i,j][0]*w
            x,y = vertex[i],vertex[j]
            for t in range(M):
                x[t] += w*l[t]
                y[t] += w*r[t]
    assert den
    v = F(diag+sum(x*x for row in vertex.values() for x in row), DIV*den**2)
    lb = floor(R*(F(kl,den*T*M)-v/(2*L**2*lo2)))
    return lb,weights_out

def suggest(uk,coef):
    # Floating point only proposes a threshold. All certified quantities below
    # are computed with integers and rational arithmetic.
    a,b=min(uk)-2*max(coef),max(uk)
    for _ in range(64):
        s=(a+b)/2
        if sum(max(u-s,0)/(2*c) for u,c in zip(uk,coef))>1:a=s
        else:b=s
    return round(b)

def analyze(parts,stats,cost):
    uk = [ceil(R*bounds(orb,cost)[1]) for orb in parts]
    var = [F(sum(stats[e][0] for e in orb),DIV*len(orb)**2) for orb in parts]
    coef = [floor(R*d/(2*H**2*hi2)) for d in var]
    assert min(coef)>0
    s = max(0,suggest(uk,coef))  # pair prior mass is at most one
    ub = ceil(s+sum(F((u-s)**2,4*c) for u,c in zip(uk,coef) if u>s))
    ub = min(ub,max(uk))
    lb,weight = -1,None
    for mul in (1.0,1.3,1.72,2.0):
        t = suggest(uk,[c*mul for c in coef])
        scores=[round(F(max(0,u-t)*10**12,c*len(orb))) for orb,u,c in zip(parts,uk,coef)]
        if not any(scores):continue
        a,w = make_witness(scores,parts,stats,cost)
        if a>lb:lb,weight=a,w
    assert 0 < lb <= ub
    return dict(lower=lb,upper=ub,threshold=s,orbit_count=len(parts),
        witness_representative_and_weight_per_edge=weight)

def main():
    if not __debug__:raise RuntimeError('enable assertions')
    d={"units":"1e-12 bits per report. Divide by 1e6 for microbits.",
       "scope":"Worst prior, one fresh public selector + shifts, n=128, p=19/32, q=21/32, sizes 1 and 2.",
       "sha256":{}}
    for name in ("capped", "mean", "baseline"):
        words, cost, ovs, _, digest = bank_data(name)
        d["sha256"][name+".bin"] = digest
        stats = edge_stats(words, ovs)
        d[name] = {}
        for op, m, path in layouts(name):
            raw = path.read_bytes()
            d["sha256"][path.name] = sha256(raw).hexdigest()
            parts = list(group(list(raw), m, op))
            d[name][op+str(m)] = analyze(parts, stats, cost)
    print(json.dumps(d, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
