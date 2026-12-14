"""Check column overlaps and verify both worst-prior witnesses at a fixed address."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import lcm
import numpy as np
import independent as ck


M=32
P,Q=F(19,32),F(21,32)
LN=ck.LN2
UNIT=10**16


def bounds(l,u,scale=UNIT):
    return [l*scale//1,-((-u*scale)//1)]


def mask_set(file):
    raw=file.read_bytes()
    assert len(raw)==512
    words=[int.from_bytes(raw[j:j+4],'little') for j in range(0,len(raw),4)]
    assert all(x.bit_count()==19 for x in words)
    return sha256(raw).hexdigest(),np.array([ck.orbit(x,M) for x in words],dtype=np.uint32)


def valid(orbit):
    hist=Counter(); first=None
    for i,j in combinations(range(len(orbit)),2):
        counts=np.bitwise_count(orbit[i,0] & orbit[j])
        if first is None and int(max(counts))>17:
            first=[i,j,int(counts.argmax()),int(counts.max())]
        hist.update(map(int,counts))
    return dict(overlap_hist=hist,checked=sum(hist.values()),
                invalid_count=sum(v for k,v in hist.items() if k<6 or k>17),
                first_violation=first)


def witness(orbit,report):
    # This path examines all 32×32 shifts at one physical address per pair.
    edges=list(combinations(range(len(orbit)),2))
    h,l,deviations=ck.deviations(P,Q,M)
    unit=lcm(*(v.denominator for v in deviations.values()))
    lookup=np.zeros(M+1,dtype=np.int64)
    for k,v in deviations.items(): lookup[k]=int(v*unit)
    c_lo,c_hi=1/(2*h*h*LN[1]),1/(2*l*l*LN[0])
    calc={}
    for k in range(6,18):
        w=h*l+deviations[k]
        lnlo,lnhi=ck.log_interval(w/(h*l))
        calc[k]=tuple(2*(P-F(k,M))*(w*v-(w-h*l))/(M*d) for v,d in [(lnlo,LN[1]),(lnhi,LN[0])])
    rows={}
    for i,j in edges:
        hit=np.bitwise_count(orbit[i,:,None]&orbit[j,None,:])
        mask=((orbit[i,:,None]^orbit[j,None,:])&1).astype(bool)
        diff=lookup[hit]*mask
        a=tuple(map(int,diff.sum(axis=1))); b=tuple(map(int,diff.sum(axis=0)))
        s=sum(int(v)**2 for v in diff.flatten())
        d=M*s-sum(x*x for x in a+b)
        assert sum(a)==sum(b)==0 and d>=0
        cnt=Counter(map(int,hit[0]))
        logs=[sum(v*calc[k][side] for k,v in cnt.items()) for side in (0,1)]
        # Use a finer grid than the one in minimax.py.
        rows[i,j]=(a,b,d,bounds(*logs,scale=10**21))
    scale=M**3*unit**2
    checked={}
    for label,prior in report['witnesses'].items():
        weights={(i,j):count for i,j,count in prior['rational_edge_tickets']}
        z=sum(weights.values())
        assert z==10**9
        shared=[[0]*M for i in orbit]
        for (i,j),w in weights.items():
            a,b,d,logs=rows[i,j]
            for v in range(M):
                shared[i][v]+=w*a[v]; shared[j][v]+=w*b[v]
        cov={}
        for (i,j),(a,b,d,logs) in rows.items():
            cov[i,j]=F(weights.get((i,j),0)*d+sum(v*w for v,w in zip(a,shared[i]))
                       +sum(v*w for v,w in zip(b,shared[j])),scale*z)
        var=sum(F(w,z)*cov[e] for e,w in weights.items())
        assert var==F(prior['marginal_variance'])
        low=sum(F(w*rows[e][3][0],z*10**21) for e,w in weights.items())-c_hi*var
        upper=c_lo*var+max(F(0),max(F(rows[e][3][1],10**21)-2*c_lo*cov[e] for e in edges))
        checked[label]=bounds(low,upper)
    return [max(v[0] for v in checked.values()),min(v[1] for v in checked.values())]


