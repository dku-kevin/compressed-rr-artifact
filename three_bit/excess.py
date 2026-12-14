"""Validate the three-bit certificate and enclose its worst-prior excess.

The total mass on pairs is the argument of Delta. All logarithms in the
endpoint and derivative bounds use rational enclosures. Diagnostic entropy
and tail masses in the metadata only are rounded for display.
"""
import json, hashlib
from pathlib import Path
from fractions import Fraction as F
from math import comb, log2, fsum, floor, ceil
from itertools import permutations, combinations
from collections import Counter, defaultdict
from functools import lru_cache
if not __debug__: raise RuntimeError('Enable assertions.')
def read(name):
    data=Path(__file__).with_name(name+'.json').read_bytes()
    print(name,hashlib.sha256(data).hexdigest())
    return json.loads(data)

templates={tuple(k):v for k,v in read('frozen_masks')}
records=read('joint_certificate')
p,q=F(19,32),F(21,32)
H,L=q/p,(1-q)/(1-p)
u,l=H*H,L*L
n=128
orders=list(permutations(range(4)))
totals=defaultdict(F)
# Each dictionary represents sum(coeff[x] * log2(x)).
terms=[defaultdict(F) for i in range(3)]
def moment(w,a,b):
    terms[0][a]+=w*a
    terms[1][b]+=w*b
    terms[2][a]+=w*(b-a)
leak=F(0)
dist=[]
count=0
for key,priority,side,wt in records:
    g,j,t,v,nlow=key
    cols=templates[tuple(key)]
    assert len(cols)==n and all(0<=c<1<<g for c in cols)
    # Sort physical row numbers by priority, then row number. Work with
    # multiplicities of column patterns, preserving all distinct placements.
    freq=Counter(cols)
    patterns=list(freq)
    rows=range(g)
    deg=[sum((c>>i)&1 for c in cols) for i in rows]
    assert deg==[t]*nlow+[v]*(g-nlow)
    mass=F(wt)
    unit=mass/g
    dist.append(mass*(l+(u-l)*F(j,g)))
    assert mass>0
    for term in terms[:2]:
        term[u]+=unit*j*u
        term[l]+=unit*(g-j)*l
    densities=[]
    for r in (1,2):
        hots=[0]*g
        hits=Counter()
        tagged=Counter()
        def inputs():
            for x in patterns:
                if r==1: yield x,0,freq[x]
                elif freq[x]>=2: yield x,x,comb(freq[x],2)
            if r==2:
                for x,y in combinations(patterns,2):yield x,y,freq[x]*freq[y]
        size=0
        for x,y,m in inputs():
            h=[((x>>i)&1)+((y>>i)&1) for i in rows]
            if r==1:
                chosen=sorted(rows,key=lambda i:orders[priority].index(2*(deg[i]!=t)+h[i]))[:j]
            else:
                certain=[i for i in rows if h[i]==2]
                others=sorted((i for i in rows if h[i]==1),key=lambda i:deg[i],reverse=not side)
                assert len(certain)<=j<=len(certain)+len(others)
                chosen=certain+others[:j-len(certain)]
            for i in rows:hits[deg[i],h[i]]+=m
            for i in chosen:
                hots[i]+=m
                tagged[deg[i],h[i]]+=m
            size+=m
        assert size==comb(n,r) and sum(hots)==size*j
        count+=size
        for (d,h),c in hits.items():totals[r,d,h]+=unit*(l*c+(u-l)*tagged[d,h])/size
        densities.append([l+(u-l)*F(h,size) for h in hots])
    for a,b in zip(*densities):
        leak+=unit*(u if a>l or b>l else l)
        moment(-unit,a,b)
assert sum(dist)==1 and len(dist)==511 and count==4218816
for r in (1,2):
    for d in range(n+1):
        for h in range(r+1):
            k=d-h
            target=F(0) if not 0<=k<=n-r else comb(r,h)*q**h*(1-q)**(r-h)*comb(n-r,k)*p**k*(1-p)**(n-r-k)
            assert totals[r,d,h]==target
print('records, placements, class identities checked:',len(dist),count,645)
print('record-label entropy only, bits:',fsum(-float(x)*log2(float(x)) for x in dist))
print('min probability, longest denominator:',float(min(dist)),max(x.denominator.bit_length() for x in dist))
for limit in (F(1,10**6),F(1,10**15)):
    print('tail',limit,len([x for x in dist if x<limit]),float(sum(x for x in dist if x<limit)))
zy=F(0)
for i in range(n+1):
    w=comb(n,i)*p**i*(1-p)**(n-i)
    zy+=w*(u if i>=2 else H if i==1 else L)
    a=(H*i+L*(n-i))/n
    b=(u*comb(i,2)+H*L*i*(n-i)+l*comb(n-i,2))/comb(n,2)
    moment(w,a,b)
for t,r in zip(terms,(1,2,1)):
    t[H]-=r*q
    t[L]-=r*(1-q)
assert leak>zy and zy<u
print('positive pre-log increases ZT-ZY, u-ZY:',float(leak-zy),float(u-zy))
@lru_cache(None)
def ln_interval(x):
    z=(x-1)/(x+1)
    assert abs(z)<=F(1,3)
    # 19 odd terms with a geometric upper bound on the remaining magnitudes.
    s=0
    for j in range(37,0,-2):s=F(2,j)+s*z*z
    error=2*abs(z)**39/(39*(1-z*z))
    return z*s-error,z*s+error
def bound(coeff):
    unit=10**30
    lo=hi=0
    for x,c in coeff.items():
        a,b=ln_interval(x)
        lo+=floor(min(a*c,b*c)*unit)
        hi+=ceil(max(a*c,b*c)*unit)
    ends=[F(number,unit)/d for d in ln_interval(F(2)) for number in (lo,hi)]
    return min(ends),max(ends)
expected = {"Delta(0)": (2756013704340,2756013704341),
            "Delta(1)": (1584408471299,1584408471300),
            "derivative(0+)": (-322578833119,-322578833118)}
for name,t in zip(('Delta(0)','Delta(1)','derivative(0+)'),terms):
    a,b=bound(t)
    assert (floor(a*10**14),ceil(b*10**14))==expected[name]
    print(name,'in [',floor(a*10**14),',',ceil(b*10**14),'] / 10^14 bits')
    if name.startswith('deriv'):assert b<0
    if name=='Delta(0)':assert 0<a<=b<F('0.02756013704341')
print('PASS')
