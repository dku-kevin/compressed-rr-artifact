"""Explicit exact Bayes list-size-two calculation with public relabeling.
Python >=3.11, no dependencies. Inputs: --artifact (root with data and expected)
and --layouts (directory of cyclic orderings).
No previously computed success value enters the calculation.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm, prod
from pathlib import Path
import argparse
import json

H, L = F(21,19), F(11,13)
A, B = H*H, L*L
M = 32
MIX = {j: (32-j*A-(j-6)*B)/(38-2*j) for j in range(6,18)}
UNIT = lcm(*(x.denominator for x in [H,L,A,B,H*L,*MIX.values()]))
def units(x):
    q = x * UNIT
    assert q.denominator == 1
    return int(q)

def max_hist(hists):
    """Integer max-sum over independent discrete random scores."""
    levels = sorted(set().union(*hists))
    total = 0
    # Walk thresholds from high to low. Count tuples below each threshold.
    remain = [sum(h.values()) for h in hists]
    prev = prod(remain)
    for value in reversed(levels):
        for i,h in enumerate(hists):
            remain[i] -= h.get(value,0)
        cur = prod(remain)
        total += (prev-cur)*value
        prev = cur
    assert prev == 0
    return total

def histograms(words, pair, mass, shared, real):
    """Enumerate only the phases of coordinates shared with other scores."""
    indices = tuple(x for x in pair if x in shared)
    if len(pair)==1:
        assert not indices
        return indices, {(): {mass*units(H):19, mass*units(L):13}}
    assert len(pair)==2 and pair[0]!=pair[1]
    i,j = pair
    left,right = words[i],words[j]
    k = [sum(((left>>s)&1)*((right>>((s+d)%32))&1) for s in range(32)) for d in range(32)]
    assert sum(k)==361 and min(k)>=6 and max(k)<=17
    hh,ll = units(A)*mass, units(B)*mass
    mix = [units(MIX[t] if real else H*L)*mass for t in k]
    if not indices:
        hist = Counter({hh:361,ll:169})
        for d in range(32):
            hist[mix[d]] += 2*(19-k[d])
        assert sum(hist.values())==1024 and sum(v*f for v,f in hist.items())==1024*UNIT*mass
        return (), {():hist}
    hists = {}
    for a,b in product(range(M),repeat=2):
        bits = ((left>>a)&1)+((right>>b)&1)
        val = (ll,mix[(b-a)%M],hh)[bits]
        key = tuple(v for c,v in zip(pair,(a,b),strict=True) if c in shared)
        hists.setdefault(key,Counter())[val] += 1
    return indices,hists

def expected_second(words,candidates,real):
    degree = Counter(i for pair,_ in candidates for i in pair)
    shared = [i for i,d in degree.items() if d>1]
    tables = [histograms(words,pair,mass,shared,real) for pair,mass in candidates]
    total = 0
    for choices in product(range(M),repeat=len(shared)):
        s = dict(zip(shared,choices,strict=True))
        total += max_hist([table[tuple(s[j] for j in keys)] for keys,table in tables])
    return F(total,UNIT*M**len(degree))

def maps(path,kind,size):
    pi=list(path.read_bytes())
    assert sorted(pi)==list(range(128))
    for r in range(size):
        mapping=[0]*128
        for j,orig in enumerate(pi):
            dest = j^r if kind=='xor' else j-j%size+(j+r)%size
            mapping[orig]=pi[dest]
        assert sorted(mapping)==list(range(128))
        yield mapping

def run(artifact,layouts):
    data = artifact/'data'
    coords = json.loads((data/'domain_masks.json').read_text(encoding='utf-8'))
    hosts = json.loads((data/'hosts.json').read_text(encoding='utf-8'))['strict']['domains']
    hosts = sorted(((row['count'],row['domain']) for row in hosts),reverse=True)
    top = hosts[0][0]
    assert len(hosts)==10 and top*B>hosts[1][0]*A
    viable=[(n,d) for n,d in hosts[1:] if n*A>=hosts[1][0]*B]
    denom = sum(x[0] for x in hosts)
    def evaluate(words,g,real):
        cohorts=[]
        for c in range(32):
            cand=[(tuple(g[i] for i in coords[d][c]),n) for n,d in viable]
            cohorts.append((top+expected_second(words,cand,real))/denom)
        return sum(cohorts)/32
    native = None
    result={'cohorts':32,'candidate_count_for_second':len(viable),'reports':1,'gains_unit':'percentage points','banks':{}}
    control=json.loads((artifact/'expected/single.json').read_text(encoding='utf-8'))
    for name in ('mean','capped','baseline'):
        raw=(data/(name+'.bin')).read_bytes()
        assert len(raw)==512
        words=[int.from_bytes(raw[k:k+4],'little') for k in range(0,512,4)]
        assert all(w.bit_count()==19 for w in words)
        base=evaluate(words,list(range(128)),False)
        assert base==F(control['exact_native'])
        if native is None:
            native=base
            result['native_top2']=str(native)
        assert native==base
        result['banks'][name]={}
        for kind,size in [('xor',1),('xor',32),('cycle',16),('cycle',32),('cycle',64)]:
            path = data/'coordinate_permutation.bin' if kind=='xor' else layouts/f'cycle_{name}_{size}.bin'
            values=[evaluate(words,g,True) for g in maps(path,kind,size)]
            exact=sum(values)/size
            assert min(values)>=native
            if size==1:
                assert exact == F(control['banks'][name]['exact_top2'])
            result['banks'][name][kind+str(size)]={
                'top2':str(exact),'gain_pp':float(100*(exact-native)),
                'least_selector_gain_pp':float(100*(min(values)-native)),
                'greatest_selector_gain_pp':float(100*(max(values)-native))}
            print(name,kind,size,float(100*(exact-native)),flush=True)
    return result
if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('--artifact',type=Path,required=True)
    parser.add_argument('--layouts',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    values=run(args.artifact,args.layouts)
    args.out.write_text(json.dumps(values,indent=2)+'\n',encoding='utf-8')
