"""Reconstruct the seven- and eight-row tables from their degree constraints."""
from functools import lru_cache
from itertools import combinations
from math import comb


N=128


def rotations(mask):
    return sorted({((mask<<i)|(mask>>(8-i)))&255 for i in range(8)})


ORBITS={j:[row for mask in range(1,255) if mask.bit_count()==j
           and len(row:=rotations(mask))==8 and row[0]==mask] for j in range(9)}


@lru_cache(maxsize=None)
def restricted_degrees(g,j,diff):
    layer=j+(1 if diff>0 else -1)
    base=[sum(1<<i for i in block) for block in combinations(range(g),layer)][:abs(diff)]
    return base,[sum(m>>i&1 for m in base) for i in range(g)]


def masks(book):
    g,j,t,v,low_rows=book
    assert g in (7,8) and 0<j<g
    target=[t]*low_rows+[v]*(g-low_rows)
    diff=sum(target)-N*j
    # A column with j+1 or j-1 ones accounts for one unit of degree imbalance.
    first=None
    if abs(diff)<=comb(g,j+(1 if diff>0 else -1)):
        first,used=restricted_degrees(g,j,diff)
        rem=[a-b for a,b in zip(target,used,strict=True)]
    if first is not None and all(0<=a<=N-len(first) for a in rem):
        base=first.copy()
    else:
        # Complete cyclic orbits distribute these columns evenly among rows.
        assert g==8 and diff%g==0
        step=diff//g
        group=j+(1 if step>0 else -1)
        base=[m for orbit in ORBITS[group][:abs(step)] for m in orbit]
        assert len(base)==abs(diff)
        rem=[d-abs(step)*group for d in target]
    for _ in range(N-len(base)):
        high=sorted(range(g),key=lambda i:(-rem[i],i))[:j]
        base.append(sum(1<<i for i in high))
        for i in high:
            rem[i]-=1
    assert rem==[0]*g and len(base)==N
    for x,y in combinations(base,2):
        assert (x&y).bit_count()<=j
        assert (((1<<g)-1)^(x|y)).bit_count()<=g-j
    return base


