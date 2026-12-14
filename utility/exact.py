"""Re-evaluate native, permanent and memoized top-two decisions by exact integer masses.
Variables sharing coordinates form stars or paths.
After conditioning on degree >=2 vertices, edge scores are independent.
Track top-two inclusion by sweeping score levels from high to low.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb,lcm,prod
import csv
from decimal import Decimal as D,localcontext
import json
from pathlib import Path
art=Path(__file__).resolve().parent.parent
read=lambda filename:json.loads((art/filename).read_text(encoding='utf8'))
traffic=read('data/traffic.json')
name=read('data/literal_sources.json')
pairs=sorted([(int(item['visits']),name[t]) for item in traffic['data'] if (t:=item['session_source_medium'].split(' /')[0]) in name],reverse=True)
masks=read('data/domain_masks.json')
count=[v for v,_ in pairs]
total=sum(count)
den=sum(int(item['visits']) for item in traffic['data'])
assert len(count)==10 and total==74850441 and den==1811092538
ES=[tuple(tuple(masks[d][c]) for _,d in pairs) for c in range(32)]
def parts(es):
    left=set(range(len(es)))
    while left:
        members={left.pop()}
        coords=set(es[next(iter(members))])
        while new:={i for i in left if coords.intersection(es[i])}:
            members.update(new)
            left-=new
            for i in new:
                coords.update(es[i])
        # Label vertices shared between two or more domains. Private vertices are -1.
        degrees=Counter(x for i in members for x in es[i])
        shared=[x for x in degrees if degrees[x]>1]
        yield tuple((i,tuple(shared.index(x) if x in shared else -1 for x in es[i])) for i in sorted(members))
graphs=[tuple(parts(es)) for es in ES]
def model(base,active):
    assert sum(base)==sum(active)
    norm=sum(base)
    den=lcm(*base)
    ratio=[a*(den//b) for a,b in zip(active,base)]
    modes=range(len(base))
    @lru_cache(None)
    def conditional(index,vals):
        levels=Counter()
        known=prod(ratio[y] for y in vals if y!=-1)
        factor=count[index]*known*den**(2-len(vals))
        for free in product(modes,repeat=vals.count(-1)):
            levels[factor*prod(ratio[x] for x in free)]+=prod(base[x] for x in free)
        return levels
    @lru_cache(None)
    def frontier(g):
        m=1+max(x for i,es in g for x in es)
        assert m<=2
        private=[norm**es.count(-1) for i,es in g]
        delta=defaultdict(lambda:[0,0])
        for dep in product(modes,repeat=m):
            ww=prod(base[x] for x in dep)
            evt=defaultdict(list)
            for j,(i,es) in enumerate(g):
                for sc,nt in conditional(i,tuple(dep[x] if x!=-1 else -1 for x in es)).items():
                    evt[sc].append((j,nt))
            below=private.copy()
            a,b=prod(below),0
            for level in sorted(evt,reverse=True):
                for j,nt in evt[level]:
                    below[j]-=nt
                p,q=1,0
                for u,v in zip(below,private):
                    p,q=p*u,q*u+p*(v-u)
                # Change in the number of assignments yielding 0 or 1 hits.
                delta[level][0]+=ww*(p-a)
                delta[level][1]+=ww*(q-b)
                a,b=p,q
        return norm**m*prod(private),delta
    acc=F(0)
    for partition in graphs:
        events=defaultdict(list)
        a,b=[],[]
        for j,g in enumerate(partition):
            mass,delta=frontier(g)
            a.append(mass)
            b.append(0)
            for sc,(u,v) in delta.items():
                events[sc].append((j,u,v))
        size=prod(a)
        left=2*size
        value=0
        for sc in sorted(events,reverse=True):
            for j,u,v in events[sc]:
                a[j]+=u
                b[j]+=v
            p,q=1,0
            for u,v in zip(a,b):
                p,q=p*u,q*u+p*v
            value+=(left-2*p-q)*sc
            left=2*p+q
        assert left==0
        acc+=F(value,size*total*den**2)
    return acc*100/32

def gains():
    """Return differences in percentage points after checking both rational and displayed values."""
    permanent=model([5,3],[3,5])
    table=read('expected/repeated.json')['reports']
    with (art/'expected/panel-b.csv').open(encoding='utf8',newline='') as f:
        rows=list(csv.DictReader(f))
    assert [int(r['reports']) for r in rows]==[1,2,4,8,16,32]
    out={}
    with localcontext() as ctx:
        ctx.prec=56
        def display(v):return f'{D(v.numerator)/D(v.denominator):.14f}'
        for row in rows:
            m=int(row['reports'])
            # Labeled histories with j ones have equal mass conditional on the permanent bit.
            def law(x):
                return [comb(m,j)*((8-x)*2**m+x*3**j) for j in range(m+1)]
            base,active=law(3),law(5)
            assert sum(base)==sum(active)==8*4**m
            native=model(base,active)
            out[m]=gain=permanent-native
            assert gain==F(int(row['numerator_gain_pp']),int(row['denominator_gain_pp']))
            assert [display(a) for a in (permanent,native,gain)]==[row[k] for k in ('permanent_pct','native_pct','gain_pp')]
            sim=table[str(m)]['permanent_early_gain']
            mid,lo,hi=[D(str(a)) for a in (sim['estimate'],*sim['mc95'])]
            assert [mid,lo,hi]==[D(row[k]) for k in ('mc_estimate_pp','mc_low_pp','mc_high_pp')]
            assert (F(lo)<=gain<=F(hi))==(row['inside_95']=='True')==(m!=32)
            if m==8:
                assert gain==F(read('expected/eight.json')['permanent_gain_fraction'])
    return out

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Keep assertions enabled')
    for m,v in gains().items():
        print(m, f'{float(v):.12f}', 'percentage points')
