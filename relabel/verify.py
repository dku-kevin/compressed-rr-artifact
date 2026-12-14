"""Standalone exact validation of witnesses and dual bounds in tight.json.
Usage: python -B relabel/verify.py --source relabel
Inputs: relabel/tight.json, relabel/data/*.bin and data/*.bin.
"""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import ceil, floor, lcm
from pathlib import Path
import argparse, json

H,L = F(21,19), F(11,13)
# Rational natural logs via -ln(1-z), with positive tail bounded geometrically.
def log_bounds(x):
    if x<1:
        low,high=log_bounds(1/x)
        return -high,-low
    z=1-1/x
    assert 0<=z<=F(1,2)
    p=sum(z**i/i for i in range(1,121))
    return p,p+z**121/(121*(1-z))

l2,h2 = log_bounds(F(2))
R=10**12
Q=10**24
mixed={k:(32-k*H*H-(k-6)*L*L)/(38-2*k) for k in range(6,18)}
unit=lcm(*[(v-H*L).denominator for v in mixed.values()])
deltas={k:int((v-H*L)*unit) for k,v in mixed.items()}
cost={}
for k,c in mixed.items():
    assert L*L<=c<=H*H
    box=[Q*(38-2*k)*c*a/(1024*b) for a in log_bounds(c/(H*L)) for b in (l2,h2)]
    cost[k]=(floor(min(box)),ceil(max(box)))
pairs=list(combinations(range(128),2))
def compute(raw):
    assert len(raw)==512
    sets=[{i for i in range(32) if raw[j*4+i//8]&(1<<(i%8))} for j in range(128)]
    assert all(len(x)==19 for x in sets)
    out={}
    for i,j in pairs:
        overlaps=[0]*32
        for s in sets[i]:
            for t in sets[j]:
                overlaps[(t-s)%32]+=1
        assert sum(overlaps)==361 and min(overlaps)>=6 and max(overlaps)<=17
        a=sum(cost[k][0] for k in overlaps)
        b=sum(cost[k][1] for k in overlaps)
        shifts=[deltas[k] for k in overlaps]
        # Each row's XOR sum is an active subset sum or its complement.
        total=sum(shifts)
        l=[sum(shifts[(t-s)%32] for t in sets[j]) for s in range(32)]
        r=[sum(shifts[(t-s)%32] for s in sets[i]) for t in range(32)]
        for s in sets[i]: l[s]=total-l[s]
        for t in sets[j]: r[t]=total-r[t]
        assert sum(l)==sum(r)==0
        res=32*sum((38-2*k)*deltas[k]**2 for k in overlaps)-sum(v*v for v in l+r)
        assert res>0
        out[i,j]=(a,b,l,r,res)
    return out

def orbits(pi,op,m):
    assert sorted(pi)==list(range(128)) and m&(m-1)==0 and 128%m==0
    inv=[pi.index(i) for i in range(128)]
    maps=[[pi[(i^a) if op=='xor' else i-i%m+(i+a)%m] for i in inv] for a in range(m)]
    for a in range(m):
        for b in range(m):
            c=a^b if op=='xor' else (a+b)%m
            assert [maps[a][v] for v in maps[b]]==maps[c]
    left=set(pairs)
    for i,j in pairs:
        if (i,j) in left:
            orbit={tuple(sorted((g[i],g[j]))) for g in maps}
            assert orbit<=left and m%len(orbit)==0
            left-=orbit
            yield (i,j),orbit
    assert not left

def check(row,stats,parts):
    assert len(parts)==row['orbit_count']
    tau=row['threshold']
    assert tau>=0
    S=32**3*unit**2
    dual=tau*Q
    maximum=0
    for orb in parts.values():
        u=F(R*sum(stats[e][1] for e in orb),len(orb)*Q)
        c=F(R*sum(stats[e][-1] for e in orb),S*len(orb)**2)/(2*H*H*h2)
        maximum=max(maximum,u)
        if u>tau: dual+=ceil(Q*(u-tau)**2/(4*c))
    upper=ceil(min(maximum,F(dual,Q)))
    den=energy=linear=0
    vert=defaultdict(lambda:[0]*32)
    used=set()
    for u,v,w in row['witness_representative_and_weight_per_edge']:
        assert type(w)==int and w>0 and (u,v) not in used
        used.add((u,v))
        for i,j in parts[u,v]:
            a,b,l,r,res=stats[i,j]
            den+=w
            linear+=w*a
            energy+=w*w*res
            x,y=vert[i],vert[j]
            for t in range(32):
                x[t]+=w*l[t]
                y[t]+=w*r[t]
    energy+=sum(z*z for x in vert.values() for z in x)
    lower=floor(R*(F(linear,den*Q)-F(energy,den*den*S)/(2*L*L*l2)))
    assert row['lower']<=lower<=upper<=row['upper'],(row,lower,upper)
    return [lower,upper]

def main(src):
    shared=src.resolve().parent/'data'
    def path(name):
        return (src/'data' if name.startswith(('alternate_', 'cycle_')) else shared)/name
    cert=json.loads((src/'tight.json').read_text(encoding='utf-8'))
    for f,h in cert['sha256'].items():
        assert sha256(path(f).read_bytes()).hexdigest()==h
    out={}
    for name in ('mean','baseline','capped'):
        stats=compute((shared/(name+'.bin')).read_bytes())
        for key,row in cert[name].items():
            op=key.rstrip('0123456789')
            m=int(key[len(op):])
            f='coordinate_permutation.bin' if op=='xor' else f'{op}_{name}_{m}.bin'
            parts=dict(orbits(list(path(f).read_bytes()),op,m))
            out[name+'_'+key]=check(row,stats,parts)
    assert len(out)==36
    print(json.dumps({'count':len(out),'units':'1e-12 bit','revalidated':out},indent=2))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run with assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,required=True)
    main(p.parse_args().source)
