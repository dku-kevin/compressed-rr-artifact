"""Check the exchangeable-table kernel under two conditioning events.

Group ordered tables by histogram and retain their multinomial multiplicities.
The checks use rational arithmetic on finite examples.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import factorial, prod, comb
from collections import Counter
import json

N = 4
Y = tuple(range(1 << N))
Qs = F(1,16)
H, L, delta = F(11,10), F(9,10), F(51,1000)
pairs = list(combinations(range(N),2))
inputs = [(j,) for j in range(N)] + pairs
V = {x:[prod(H if y >> i & 1 else L for i in x) for y in Y] for x in inputs}
I = {x:[y for y in Y if L**2 < V[x][y] < H**2] for x in inputs}

def mult(h):
    return factorial(sum(h.values())) // prod(factorial(d) for d in h.values())

def original_event():
    # For p=1/2, q=11/20, M=8 the pair I mass is (99/100)*distance/8.
    # The B cut forces distance 4. Then the e cuts for single marks and
    # pairs are exactly |w_i-4|<=2 and |w_i+w_j-8|<=2 respectively.
    vals = [[(y>>i)&1 for i in range(4)] for y in Y]
    good = []
    for rows in combinations_with_replacement(Y,8):
        if any(sum(vals[y][i]^vals[y][j] for y in rows)!=4 for i,j in pairs):
            continue
        w = [sum(vals[y][i] for y in rows) for i in range(4)]
        if max(abs(i-4) for i in w)>2 or any(abs(w[i]+w[j]-8)>2 for i,j in pairs):
            continue
        good.append(Counter(rows))
    return good, [Qs]*16, comb(23,8)

def asymmetric_event():
    # Balance all unit transfers 0..7 -> 8..15 against 2 reverse transfers
    # per vertex. The conditioned row law is uniform at odds 2:1.
    good = [Counter({y:4 for y in Y})]
    transfers = [(x,y+8) for x in range(8) for y in range(8)]
    transfers += [(y+8,(y+d)%8) for y in range(8) for d in (0,1)]
    for i,j in transfers:
        h=good[0].copy()
        h[i]-=1
        h[j]+=1
        good.append(h)
    return good, [F(1,12)]*8+[F(1,24)]*8, len(good)

def solve(a):
    for i in range(len(a)):
        pivot = next(j for j in range(i,len(a)) if a[j][i])
        a[i],a[pivot] = a[pivot],a[i]
        a[i] = [v/a[i][i] for v in a[i]]
        for j in range(len(a)):
            if j!=i and a[j][i]:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[-1] for row in a]

def test(event):
    tables,rho,count = event()
    M = sum(tables[0].values())
    assert sum(rho)==1 and all(sum(h.values())==M for h in tables)
    prob = [mult(h)*prod(rho[y]**w for y,w in h.items()) for h in tables]
    mass = sum(prob)
    prob = [v/mass for v in prob]
    row = [sum(ps*h[y]/M for ps,h in zip(prob,tables)) for y in Y]
    assert row == [Qs]*16
    success = [mass*row[y]/rho[y] for y in Y]
    image = [Qs/a for a in success]
    assert [w/sum(image) for w in image]==rho
    lo,hi,minratio,maxerr,maxchi=F(5),F(0),F(5),F(0),F(0)
    for x in inputs:
        v,ix = V[x],I[x]
        b = sum(v[y]*Qs for y in ix)
        lam = {y:v[y]*Qs/b for y in ix}
        A = {y:{z:F(0) for z in ix} for y in ix}
        m = {y:F(0) for y in ix}
        cache = []
        for ps,h in zip(prob,tables):
            e = 1-sum(h[y]*v[y] for y in h)/M
            B = sum(h[y]*v[y] for y in ix)/M
            assert abs(e)<=delta and abs(B-b)<=delta
            d = e/B
            P = {y:h[y]*v[y]/(M*B) for y in ix}
            cache.append((e,B,d,P))
            for y in ix:
                cond = ps*h[y]/(M*Qs)
                m[y] += cond*d
                for z in ix:
                    A[y][z] += cond*P[z]
        assert all(sum(A[y].values())==1 for y in ix)
        assert all(sum(lam[y]*A[y][z] for y in ix)==lam[z] for z in ix)
        assert sum(lam[y]*m[y] for y in ix)==0
        minratio = min(minratio,min(A[y][z]/lam[z] for y in ix for z in ix))
        maxerr = max(maxerr,max(abs(v[y]*Qs*m[y]) for y in ix))
        mat = [[F(y==z)-A[y][z]+lam[z] for z in ix]+[-m[y]] for y in ix]
        f = dict(zip(ix,solve(mat)))
        assert sum(lam[y]*f[y] for y in ix)==0
        assert all(f[y]-sum(A[y][z]*f[z] for z in ix)==-m[y] for y in ix)
        out = [F(0)]*16
        chi,raw=F(0),F(0)
        for ps,h,(e,B,d,P) in zip(prob,tables,cache):
            pf = sum(P[y]*f[y] for y in ix)
            total = F(0)
            raw += ps*e**2/B
            for y,w in h.items():
                corr = d+f[y]-pf if y in ix else F(0)
                density = v[y]*(1+corr)
                lo,hi=min(lo,density),max(hi,density)
                total+=density*w/M
                out[y]+=ps*density*w/M
                chi+=ps*v[y]*corr**2*w/M
            assert total==1
        assert out==[u*Qs for u in v]
        maxchi=max(maxchi,chi)
        assert chi <= (1+16/(F(99,200)**2))*raw
    assert minratio>=F(99,200)/4 and maxerr>0
    assert lo==L**2 and hi==H**2
    return dict(rows=M, histograms_examined=count,histograms_kept=len(tables),
                accepted_ordered_tables=sum(map(mult,tables)),
                conditioning_mass=str(mass),prior_rows=sorted(set(str(r) for r in rho)),
                min_A_over_lambda=str(minratio), max_error_without_f=str(maxerr),
                corrected_range=[str(lo),str(hi)], max_chi_square=str(maxchi),
                normalization_checks=len(tables)*len(inputs),output_equalities=16*len(inputs),
                result="PASS")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    print(json.dumps({ev.__name__:test(ev) for ev in (original_event,asymmetric_event)},indent=2))
