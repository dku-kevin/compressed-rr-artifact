"""IV-A and L.1: a list of size two, within the native product channel.
Only the binary entropy/log comparison uses floating point.
"""
from fractions import Fraction as Q
from itertools import combinations,product
from math import prod,log2
if not __debug__: raise ValueError("Keep assertions enabled.")
X=list(combinations(range(4),1))+list(combinations(range(4),2))
Y=list(product([0,1],repeat=4))
assert Y[-1]==(1,1,1,1)
p,q=Q(1,2),Q(2,3)
H,L=q/p,(1-q)/(1-p)
pi={x:Q(0) for x in X}
A,B,C=(0,1),(0,2),(0,3)
pi[A],pi[B],pi[C]=Q(1,4),Q(1,4),Q(1,2)
def row(x,y):
    return prod(t if y[i] else 1-t for i in range(4) for t in [(q if i in x else p)])
native={x:tuple(row(x,y) for y in Y) for x in X}
def privacy(W):
    return max(max(col)/min(col) for col in zip(*W.values(),strict=True))
def success(W):
    return sum(sum(sorted((pi[x]*W[x][j] for x in X),reverse=True)[:2]) for j in range(len(W[A])))
def info(W):
    return sum(pi[x]*z*log2(z/sum(pi[w]*W[w][j] for w in X)) for x in X for j,z in enumerate(W[x]))
assert len(native)==10 and privacy(native)==(H/L)**2==4
assert all(sum(v)==1 for v in native.values())
assert all(native[x][-1]==Q(1,9) for x in [A,B,C])
for h in [Q(1,2),Q(1,3),Q(1,5),Q(1,32),Q(1,64),Q(1,1024)]:
    new={}
    for x,w in native.items():
        t=(1+(h if x==A else -h if x==B else Q(0)))/2
        new[x]=w[:-1]+(w[-1]*t,w[-1]*(1-t))
        assert len(new[x])==17 and new[x][:-2]+(sum(new[x][-2:]),)==native[x]
    assert privacy(new)==4 and H*(1+h)/(1-h)<=4
    gain=success(new)-success(native)
    delta=info(new)-info(native)
    t=(1+h)/2
    predicted=(1+t*log2(t)+(1-t)*log2(1-t))/18
    assert gain==h/36 and abs(delta-predicted)<1e-14
    print('h',h,'exact gain',gain,'excess (bits)',delta,'gain/sqrt(excess)',float(gain)/delta**0.5)
print('PASS: 10 inputs, 16 decoded outputs and 17 addresses. Exact law, likelihood ratio 4, gain h/36.')
