"""Finite checks for the antichain and Gram arguments, signed products in
Part G, and independent candidate selection in Part H. For a given input
size, the likelihood ratio increases with the number of active ones.
It is enough to check the upper tails, with linear interpolation between
successive masses. The unused coordinates have their reference law.
"""
import math
from fractions import Fraction as F
from itertools import product, combinations
from math import comb
assert __debug__
def hit(n,k,p,t,M):
    # exp(eps/k)=t; M=ceil(t^(k(1-p))) certified by integer power comparisons
    q=p*t/(1-p+p*t)
    e=k*(1-p)
    assert F(M-1)**e.denominator < t**e.numerator <= F(M)**e.denominator
    assert 2*k<=n and p<q<1
    for r in range(1,k+1):
        # For any Q-mass the fractional likelihood-ratio frontier dominates every event.
        # It is linear between these vertices, whereas hit probability is concave.
        z=a=F()
        for j in reversed(range(r+1)):
            z+=comb(r,j)*p**j*(1-p)**(r-j)
            a+=comb(r,j)*q**j*(1-q)**(r-j)
            assert a<=1-(1-z)**M
        assert z==a==1
    return k*(k+3)//2
def signed():
    # Mean elementary product for plus/minus scores. Direct two-sign binomial formula.
    # m large so (8104*d/m)^(d/2)<1. Require strictly negative examples.
    examples=negative=0
    for m in [200000,500000,1048576]:
        for d in [2,4,6,8,10,12,14,16]:
            L=F(8104*d,m)**(d//2)
            assert 0<L<1
            a=0
            for slope in range(65):
                p=m//2+math.isqrt(m)*slope//16
                x=sum((-1)**j*comb(m-p,j)*comb(p,d-j) for j in range(d+1))
                z=F(x,comb(m,d))
                if slope==0:assert x==(-1)**(d//2)*comb(m//2,d//2)
                assert z>=-L
                a+=z<0
                examples+=1
            assert a>0
            negative+=a
    assert (examples,negative)==(1560,485)
    print('G: nontrivial signed-product checks',examples, 'strictly negative',negative)
def gram():
    # check the affine correction of the Gram matrix for arbitrary nonempty moments 1
    # work with signed masses mu=Q+c*prod_i z where sum z=1, E_z v=0
    n=6;p=F(1,3);q=F(1,2); H=q/p; L=(1-q)/(1-p)
    for k in range(2,4):
        I=[s for r in range(k//2+2) for s in combinations(range(n),r) if len(set(s)-({0} if k%2 else set()))<=k//2]
        assert len(I)==[7,12][k-2]
        mat=[[F() for _ in I] for _ in I]
        for y in product([0,1],repeat=n):
            a=math.prod([(-L if b else H)/(H-L) for b in y])
            v=[math.prod(H if y[i] else L for i in s) for s in I]
            for i,j in product(range(len(I)),repeat=2):mat[i][j]+=a*v[i]*v[j]
        for i,j in product(range(len(I)),repeat=2):assert mat[i][j]==(0 if i!=j else (-H*L)**len(I[i]))
        print('Appendix A: polynomial identity for k',k,'Gram entries',len(I)**2)
def thresholds():
    # Coefficient threshold and the finite antichain bound
    p,q=F(19,32),F(21,32)
    H=q/p;L=(1-q)/(1-p); a=1-L;d=H-1
    def c(k):return F(2,3)-q**k/a**2-(1-q)**k/d**2
    assert c(9)<0<c(10)
    assert all(q**k*(1-a*a)**(k-2)>=F(2,3)*a*a for k in range(2,10))
    n=128;u=H*H;l=L*L
    cut=n*(sum(comb(n,j)*p**j*(1-p)**(n-j)*(l+(u-l)*j/n) for j in range(2,n-1))-1)/(u-l)
    assert F('4.0995')<cut<F('4.0996')
    print('III and I: Sperner cutoff',float(cut),'c2(k=9,10)',float(c(9)),float(c(10)))
def main():
    gram();signed()
    t=0
    for k in [2,3,4,6,8,10,16,32,64]:
        for p,h in [(F(1,2),F(5,4)),(F(19,32),F(33,32)),(F(1,3),F(9,8))]:
            t+=hit(2*k,k,p,h,math.ceil(float(h)**(k*float(1-p))))
    # Integer U=2 for every even k when p=1/2 and epsilon=ln 4.
    # At k=2, both active ones have P=4/9 > 7/16, refuting the *finite* extrapolation for i.i.d. proposals only.
    assert F(4,9)-(1-F(3,4)**2)==F(1,144)
    print('H: k=2 iid Q at U=2 fails by',F(4,9)-(1-F(3,4)**2))
    for k in [4,6,8,10,12,16,32,64]:
        # t^k=4. Use a rational upper bound on t and hence on every upper-binomial tail.
        d=10**24
        lo,hi=d,2*d
        while hi-lo>1:
            mid=(hi+lo)//2
            if mid**k<4*d**k:lo=mid
            else:hi=mid
        assert lo**k<4*d**k<=hi**k
        q=F(hi,d+hi)
        for r in range(1,k+1):
            z=a=F()
            for j in reversed(range(r+1)):
                z+=F(comb(r,j),2**r)
                a+=comb(r,j)*q**j*(1-q)**(r-j)
                assert a<=1-(1-z)**2,(k,r,j)
                t+=1
    print('H: U=2 at k=4,6,8,10,12,16,32,64 verified via rational enclosures')
    assert t==12156
    print('H: iid Q cut frontier checks',t,'including U=2')
    thresholds()
    print('PASS')
if __name__=='__main__':main()


