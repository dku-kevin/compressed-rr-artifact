"""Independent exact verifier: select physical address bits, then reconstruct native output laws."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement,permutations
from math import comb,lgamma,log,log2
from pathlib import Path
import json
import columns as check


N=128
P,Q=F(19,32),F(21,32)
A,B=(Q/P)**2,((1-Q)/(1-P))**2
ORDERS=tuple(permutations(range(4)))
DIR=Path(__file__).resolve().parent


@lru_cache(maxsize=None)
def columns(book):
    return tuple(check.masks(book))


def take(mask,number):
    chosen=0
    for _ in range(number):
        low=mask&-mask
        assert low
        chosen|=low
        mask-=low
    return chosen


def sample_classes(book,priority,side):
    g,j,t,v,low_rows=book
    raw=columns(book)
    full=(1<<g)-1
    row_degrees=[sum((x>>i)&1 for x in raw) for i in range(g)]
    assert row_degrees==[t]*low_rows+[v]*(g-low_rows)
    degree_groups={degree:sum(1<<i for i,z in enumerate(row_degrees) if z==degree)
                   for degree in set(row_degrees)}
    low=degree_groups[t]
    high=full^low
    freq=Counter(raw)
    counts=Counter()
    hot_counts=Counter()

    def add(r,groups,hot,mult):
        assert hot.bit_count()==j
        for degree,valid in degree_groups.items():
            for hits,group in enumerate(groups):
                intersection=group&valid
                counts[r,degree,hits]+=mult*intersection.bit_count()
                hot_counts[r,degree,hits]+=mult*(hot&intersection).bit_count()

    for x,mult in freq.items():
        groups=(low&~x,low&x,high&~x,high&x)
        hot=0
        for pos in ORDERS[priority]:
            group=groups[pos]
            hot|=take(group,min(j-hot.bit_count(),group.bit_count()))
        add(1,[full^x,x],hot,mult)
    for (x,nx),(y,ny) in combinations_with_replacement(freq.items(),2):
        mult=comb(nx,2) if x==y else nx*ny
        if not mult:
            continue
        mixed=x^y
        hot=x&y
        first,second=(low,high) if side else (high,low)
        for segment in (first,second):
            group=mixed&segment
            hot|=take(group,min(j-hot.bit_count(),group.bit_count()))
        assert (hot&(x&y))==(x&y) and not(hot&(full^(x|y)))
        add(2,[full^(x|y),mixed,x&y],hot,mult)
    return counts,hot_counts


def run():
    inputs=(1,2)
    archive=(DIR/'joint_certificate.json').read_bytes()
    mixture=json.loads(archive)
    measure=Counter()
    pubsum=F(0)
    refsum=F(0)
    entropy=0
    normcount=0
    counts_by_g=Counter()
    for b,s,side,weight in mixture:
        book=tuple(b)
        g,j=book[:2]
        w=F(weight)
        assert w>0
        D=B+(A-B)*F(j,g)
        state=w*D
        entropy-=float(state)*log2(float(state))
        pubsum+=state
        refsum+=w
        counts_by_g[g]+=1
        counts,hot_counts=sample_classes(book,s,side)
        for r in inputs:
            total=comb(N,r)
            assert sum(x for (d,_,_),x in counts.items() if d==r)==g*total
            assert sum(x for (d,_,_),x in hot_counts.items() if d==r)==j*total
        for key,n in counts.items():
            r,_,_=key
            # State mass times native conditional address probability.
            measure[key]+=state*(B*n+(A-B)*hot_counts[key])/(D*g*comb(N,r))
        normcount+=sum(comb(N,r) for r in inputs)
    assert pubsum==refsum==1
    checked=0
    for r in inputs:
        for t in range(N+1):
            for h in range(r+1):
                k=t-h
                rhs=F(0)
                if 0<=k<=N-r:
                    rhs=comb(r,h)*Q**h*(1-Q)**(r-h)*comb(N-r,k)*P**k*(1-P)**(N-r-k)
                assert measure[r,t,h]==rhs,(r,t,h,float(measure[r,t,h]-rhs))
                checked+=1
    return {'records':len(mixture),'record_cardinalities':dict(counts_by_g),
            'source_sha256':sha256(archive).hexdigest(),'reference_probability_sum':'1',
            'public_state_probability_sum':'1','state_and_inputs_normalized':normcount,
            'exact_native_pattern_weight_masses':checked,'max_pure_odds':str(A/B),
            'state_label_entropy_bits':entropy,'uniform_permutation_entropy_bits':lgamma(129)/log(2)}



if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
