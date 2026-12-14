"""Verify the three-bit protocol directly from its stored column masks."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
from math import comb,log
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
P,Q=F(19,32),F(21,32)
H,L=Q/P,(1-Q)/(1-P)
A,B=H*H,L*L
N=128
ORDER=list(permutations(range(4)))
TABLES={tuple(k):p for k,p in json.loads((HERE/'frozen_masks.json').read_text())}

def color(book):
    g,_,t,v,r=book
    return (1<<(g if t==v else r))-1

def choose_n(mask,n):
    result=0
    while n:
        low=mask&-mask
        if not low: raise ValueError('insufficient selected addresses')
        result|=low
        mask-=low;n-=1
    return result

def prioritized(first,last,n):
    a=min(n,first.bit_count())
    return choose_n(first,a)|choose_n(last,n-a)

def high_rows(book,order,orientation,labels):
    g,j=book[:2]
    all_rows=(1<<g)-1
    lo=color(book);hi=all_rows^lo
    if len(labels)==1:
        x=labels[0]
        buckets=[lo&~x,lo&x,hi&~x,hi&x]
        answer=0
        for b in ORDER[order]:
            take=min(j-answer.bit_count(),buckets[b].bit_count())
            answer|=choose_n(buckets[b],take)
    else:
        x,z=labels
        common=x&z;mixed=x^z
        remain=j-common.bit_count()
        if remain<0:raise ValueError('both-on exceeds entire budget')
        first,last=(lo,hi) if orientation else (hi,lo)
        answer=common|prioritized(mixed&first,mixed&last,remain)
        assert answer&common==common and not(answer&(~(x|z))&all_rows)
    assert answer.bit_count()==j and answer&~all_rows==0
    return answer

@lru_cache(None)
def row_shape(book):
    g,_,t,v,k=book
    masks=TABLES[book]
    assert len(masks)==128 and all(0<=m<(1<<g) for m in masks)
    hist=[sum(m>>a&1 for m in masks) for a in range(g)]
    assert hist==[t]*k+[v]*(g-k)
    return tuple(hist)

@lru_cache(None)
def singles(book,order):
    g=book[0]
    hist=row_shape(book)
    counts=Counter();hit=[0]*g
    for x in TABLES[book]:
        h=high_rows(book,order,0,[x])
        for a in range(g):
            if h>>a&1:
                counts[hist[a],(x>>a)&1]+=1
                hit[a]+=1
    tv=(A-B)*F(sum(z*(128-z) for z in hit),g*128*127)
    return counts,tv

@lru_cache(None)
def pairs(book,orientation):
    g=book[0]
    hist=row_shape(book)
    indices=Counter(TABLES[book])
    # Multiplicities here correspond to actual distinct coordinate labels.
    keys=list(indices)
    selected=Counter();total=Counter();endpoints=Counter()
    for i,x in enumerate(keys):
        for z in keys[i:]:
            f=comb(indices[x],2) if x==z else indices[x]*indices[z]
            if not f:continue
            h=high_rows(book,0,orientation,[x,z])
            for a in range(g):
                b=((x>>a)&1)+((z>>a)&1)
                v=(h>>a)&1
                total[hist[a],b]+=f
                if v:selected[hist[a],b]+=f
                endpoints[b,v]+=f
    assert endpoints[2,0]==endpoints[0,1]==0
    assert sum(total.values())==g*comb(N,2)
    return selected,total

def verify(file):
    data=(HERE/file).read_bytes()
    vertices=json.loads(data)
    assert set(TABLES)=={tuple(row[0]) for row in vertices}
    base=Counter();actual=Counter();physical=F(0);tv=F(0)
    for key,order,side,weight in vertices:
        book=tuple(key)
        atom=F(weight);g,j=book[:2]
        assert atom>0
        physical+=atom*(B+(A-B)*F(j,g))
        hist=row_shape(book)
        for w in hist:base[w]+=atom/g
        on,partial_tv=singles(book,order)
        tv+=atom*partial_tv
        for k,nrows in Counter(hist).items():
            for bit in (0,1):
                hit_all=nrows*(k if bit else 128-k)
                actual[k,1,bit]+=atom*(B*hit_all+(A-B)*on[k,bit])/(g*128)
        selected,total=pairs(book,side)
        for (k,h),n in total.items():
            actual[k,2,h]+=atom*(B*n+(A-B)*selected[k,h])/(g*comb(N,2))
    assert physical==1 and sum(base.values())==1
    eq=0
    for k in range(129):
        pk=comb(128,k)*P**k*(1-P)**(128-k)
        assert base[k]==pk
        for s in (1,2):
            for h in range(s+1):
                # Probability of K and h ones among s active coordinates;
                # all fixed ordered patterns with h ones have identical probability.
                choose=comb(k,h)*comb(128-k,s-h) if h<=k and s-h<=128-k else 0
                goal=pk*F(choose,comb(128,s))*H**h*L**(s-h)
                assert actual[k,s,h]==goal,(k,s,h,actual[k,s,h],goal)
                eq+=1
    assert tv>Q-P
    return dict(vertices=len(vertices),tables=len(TABLES),with_empty=False,
                reference_weight_checks=129,full_native_probability_checks=eq,
                physical_setup_sum=str(physical),reference_sum=str(sum(base.values())),
                exact_native_odds=str(A/B),epsilon=log(A/B),
                singleton_pair_native_tv=str(Q-P),singleton_pair_transcript_tv=str(tv),
                singleton_pair_transcript_tv_decimal=float(tv),certificate_sha256=sha256(data).hexdigest())


if __name__ == "__main__":
    print(json.dumps(verify("joint_certificate.json"), indent=2))
