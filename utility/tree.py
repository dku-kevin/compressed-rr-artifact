"""Independent check of six memoized horizons.
Pass zero-event and one-event weights from leaves to roots at each threshold.
Only the archived masks, host counts and comparison CSV are read. All arithmetic is integer or Fraction.
"""
from pathlib import Path
from collections import defaultdict
from math import lcm,prod
from bisect import bisect_right
from fractions import Fraction as F
from itertools import accumulate
from functools import cache
import json,csv
p=Path(__file__).resolve().parent.parent/'data'
rows=json.loads((p/'hosts.json').read_text())['strict']['domains']
pos=json.loads((p/'domain_masks.json').read_text())
n=[v['count'] for v in rows]
def evaluate(m):
    if m==0:
        a,b=[5,3],[3,5]
    else:
        # direct convolution of m Bernoulli trials conditioned on permanent bit
        def law(one):
            u=[1]
            for _ in range(m):
                u=[(4-one)*x+one*y for x,y in zip(u+[0],[0]+u)]
            return u
        r=list(zip(law(2),law(3)))
        a,b=[5*u+3*v for u,v in r],[3*u+5*v for u,v in r]
    den=lcm(*a)
    R=[j*(den//i) for i,j in zip(a,b)]
    assert R==sorted(R)
    levels=[[[v*x*y for y in R] for x in R] for v in n]
    @cache
    def circuit(tree):
        count=0
        scores=set()
        def collect(t):
            nonlocal count
            count+=1
            for label,child in t:
                for line in levels[label]:
                    scores.update(line)
                collect(child)
        collect(tree)
        size=sum(a)**count
        def subtree(t,h):
            z=a[:]
            o=[0]*len(z)
            for label,child in t:
                u,v=subtree(child,h)
                # prefix counts for assignments with score <= h.
                p=list(accumulate(u,initial=0))
                q=list(accumulate(v,initial=0))
                for i,grid in enumerate(levels[label]):
                    j=bisect_right(grid,h)
                    safe=p[j]
                    once=q[j]+p[-1]-safe
                    z[i],o[i]=z[i]*safe,o[i]*safe+z[i]*once
            return z,o
        out={}
        for level in sorted(scores):
            p,q=subtree(tree,level)
            out[level]=sum(p),sum(q)
        return size,out,count==2
    @cache
    def single(i):
        return sum(a),{n[i]*x*den:(s,sum(a)-s) for x,s in zip(R,accumulate(a))},True
    average=F(0)
    for c in range(32):
        g=defaultdict(list)
        components=[]
        for i,v in enumerate(rows):
            xy=pos[v['domain']][c]
            if len(xy)==1:
                components.append(single(i))
            else:
                x,y=xy
                g[x].append((i,y))
                g[y].append((i,x))
        assert all(xy[0] not in g for v in rows if len(xy:=pos[v["domain"]][c])==1)
        seen=set()
        def tree(root,parent):
            assert root not in seen
            seen.add(root)
            return tuple((i,tree(x,root)) for i,x in g[root] if x!=parent)
        for x in g:
            if x not in seen:
                components.append(circuit(tree(x,None)))
        events=defaultdict(list)
        terms=[]
        mass=prod(w for w,tab,one in components)
        for i,(w,tab,one) in enumerate(components):
            terms.append((0,w if one else 0))
            for val,z in tab.items():
                events[val].append((i,z))
        prev=0
        sum2=0
        for h in sorted(events):
            z,o=1,0
            for v,u in terms:
                z,o=z*v,z*u+o*v
            sum2+=(2*mass-2*z-o)*(h-prev)
            for i,z in events[h]:
                terms[i]=z
            prev=h
        average+=F(sum2,mass*sum(n)*den**2)
    return average*100/32
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Keep assertions enabled')
    permanent=evaluate(0)
    with (p.parent/'expected/panel-b.csv').open(encoding='utf8',newline='') as fp:
        targets=list(csv.DictReader(fp))
    assert [int(r['reports']) for r in targets]==[1,2,4,8,16,32]
    for row in targets:
        m=int(row['reports'])
        gain=permanent-evaluate(m)
        assert (gain.numerator,gain.denominator)==(int(row['numerator_gain_pp']),int(row['denominator_gain_pp']))
    print('Independent threshold recursion verified all six exact gains as reduced fractions.')
