"""Exact checks for the joint-cost estimates and the signed overlap moment."""
from math import comb
from fractions import Fraction as F

def cover():
    # h(y) = max(w,n-w)+2, at least 66 for n=128.
    n=128
    s=sum(F(comb(n,w),2+max(w,n-w)) for w in range(2,n-1))
    # Every regular row appearing at fewer than three z can be charged
    # to a z at which it contains the whole regular family.
    c=3*s/(1+F(2,66))
    assert 2**123<c<2**124 and 124-5==119
    # Coarser Jensen certificate, sqrt(32)<6.
    assert 3*(F(2**128,72)-F(258,66))>(1+F(2,66))*2**123
    assert F(11*19,11*19+21*13)<F(1,2)
    # Independent fractional accounting using the actual p,q.
    alpha=F(209,482)
    t=sum(F(comb(n,w))/(1+alpha*(1+max(w,n-w))) for w in range(2,n-1))
    assert 2**123<t<2**124
    # Part E. Solve the cell congruence for binary membership indicators.
    sol=[(a,b) for a in (0,1) for b in (0,1)
         if (13*(11+21*a)-(121+462*a+441*b))%19==0]
    assert sol==[(1,1)] and 21**2*13**(n-3)%19!=0
    assert (n-2)%19==12 and 1+n+comb(n,2)+12*comb(n,2)//3==40769>2**15
    print('Total-cost equality: cell-size lower bound 40769, reply at least 16 bits.')
    print('Packed total cost: at least 124 bits. With b=5, at least 119 setup bits.')

def families():
    # Enumerate all cliques of regular rows obeying both directed differences <=1.
    visited=0
    def compatible(i,j):
        return (i&~j).bit_count()<=1 and (j&~i).bit_count()<=1
    def visit(rows,cand,n):
        nonlocal visited
        while cand:
            y=cand.pop()
            a=rows+[y]
            visited+=1
            for i in a:
                assert len(a)<=2+max(i.bit_count(),n-i.bit_count())
                if not all((j&~i)==0 for j in a):
                    assert any((j&~i) and (i&j) for j in a)
            assert sum(all((j&~i)==0 for j in a) for i in a)<=1
            visit(a,[j for j in cand if compatible(y,j)],n)
    for n in range(4,9):
        visit([],[y for y in range(1<<n) if 2<=y.bit_count()<=n-2],n)
    print('All compatible nonempty regular families for n=4..8:',visited)

def overlap():
    ct=0
    for m in range(3,33):
        for s in range(m+1):
            for t in range(m+1):
                # Check signed third moment by summing the full law, clearing denominators.
                total=sum(comb(s,j)*comb(m-s,t-j)*(m*j-s*t)**3
                          for j in range(max(s+t-m,0),min(s,t)+1))
                assert total*(m-1)*(m-2)==comb(m,t)*s*t*(m-s)*(m-t)*(m-2*s)*(m-2*t)
                ct+=1
    print('Signed hypergeometric third moment for M=3..32, all column-weight pairs:',ct)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Disable Python optimization')
    cover()
    families()
    overlap()
