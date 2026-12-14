"""Exact identities for the slice projection, block kernels, and stopped prefix.
All inputs are deterministic. These tests check finite ingredients only.
"""
from itertools import combinations as subsets, permutations, product
from math import prod, comb
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict

def avg(seq):
    seq=list(seq)
    return sum(seq,F())/len(seq)
def falling(n,t):
    return prod(range(n-t+1,n+1))
def average_product(z,d):
    return avg(prod(z[i] for i in A) for A in subsets(range(len(z)),d))
def elementary(z,d):
    # Newton identities, independent of explicit sampling.
    e=[F(1)]
    for t in range(1,d+1):
        e.append(sum((-1)**(i-1)*sum(a**i for a in z)*e[t-i]
                     for i in range(1,t+1))/t)
    return e[-1]/comb(len(z),d)

def slice_test(n,k,p,q):
    I=range(n); X=list(subsets(I,k))
    gam=(q-p)/(p*(1-p))
    a=lambda j:F(falling(k,j)*falling(n-k,j),falling(n,2*j))
    ix=list(subsets(I,2))
    tested=0
    # All distinct row weights, including impossible deletions.
    for w in range(n+1):
        y=[int(i<w) for i in I]
        v=[1+gam*(t-p) for t in y]
        def h(j):
            return (average_product(v[j:n-j],k-j) if j<=w<=n-j else F(1))
        mass=1/h(0)
        b=[mass*h(1)*(vi-avg(v)) for vi in v]
        C=[vi-avg(v) for vi in v]
        D=[[mass*h(2)*ci*cj for cj in C] for ci in C]
        u_sum=-sum(D[i][i] for i in I)/(2*(n-1))
        u=[(-D[i][i]-u_sum)/(n-2) for i in I]
        J={(i,j):D[i][j]-u[i]-u[j] for i,j in ix}
        assert all(sum(v1 for pair,v1 in J.items() if i in pair)==0 for i in I)
        R=[mass*prod(v[i] for i in t)-1 for t in X]
        A=[sum(b[i] for i in t) for t in X]
        B=[sum(J[z] for z in subsets(t,2)) for t in X]
        assert avg(R)==avg(A)==avg(B)==0
        inner=lambda U,V:avg(x*y for x,y in zip(U,V))
        assert inner(A,B)==0
        assert inner(A,A)==inner(R,A)==a(1)*sum(t*t for t in b)
        assert inner(B,B)==inner(R,B)==a(2)*sum(t*t for t in J.values())
        # Test against a spanning family independently.
        for i in I:
            assert sum((r-f) for t,r,f in zip(X,R,A) if i in t)==0
        for i,j in ix:
            assert sum((r-f-g) for t,r,f,g in zip(X,R,A,B) if i in t and j in t)==0
        tested+=len(X)
    return tested

def block_test(k):
    # D_j and q_j are tested on each ordered block partition before averaging.
    n=2*k
    data=[[int(i%3==0) for i in range(n)],
          [int(i%2==0) for i in range(n)],[1]*n,[0]*n]
    z=[[F(3*v-1,5) for v in row] for row in data]
    L=range(len(z)); weights=[F(t,19) for t in (2,5,7,3)]
    tested=0
    for offset in range(n):
        B=[((2*i+offset)%n,(2*i+1+offset)%n) for i in range(k)]
        means=[[avg(z[u][i] for i in block) for block in B] for u in L]
        rs={t:sum(weights[u]*prod(1+z[u][i] for i in t) for u in L)-1
            for t in product(*B)}
        power=F()
        for j in range(k+1):
            for S in subsets(range(k),j):
                # binary contrast coefficient squared equals ANOVA projection norm.
                coeff=avg(x*prod(1 if t[i]==B[i][0] else -1 for i in S) for t,x in rs.items())
                power+=coeff**2
                if not S:continue
                direct=avg(sum(weights[u]*prod(z[u][t[i]] for i in S) for u in L)**2 for t in rs)
                q=D=F()
                for u,v in product(L,repeat=2):
                    b,c=means[u],means[v]
                    K=[avg(z[u][i]*z[v][i] for i in block) for block in B]
                    D+=weights[u]*weights[v]*prod(K[i] for i in S)
                    q+=weights[u]*weights[v]*prod((K[i]-b[i]*c[i]) if i in S else
                              (1+b[i])*(1+c[i]) for i in range(k))
                assert D==direct and q==coeff**2
                tested+=1
        assert power==avg(x*x for x in rs.values())
    return tested

def prefix_test():
    n,k,d=9,5,2
    j=k-d; I=tuple(range(n))
    p,q=F(1,3),F(9,10)
    H,L=q/p,(1-q)/(1-p)
    rows=[[int(i in s) for i in I] for s in [(0,1,2),(0,2,4,6),(0,3,5,7)]]
    v=[[H if bit else L for bit in y] for y in rows]
    a=[F(7,10),F(1,5),F(1,10)]
    @lru_cache(None)
    def B(h,x):
        return avg(prod(v[h][i] for i in t) for t in subsets([i for i in I if i not in x],k-len(x)))
    def weights(x):
        return tuple(a[h]*prod(v[h][i] for i in x)*B(h,x)/B(h,()) for h in range(3))
    killed=[F()]*3;live=[F()]*3;G=U=None;stopped=0
    surv=set()
    for t in range(j+1):
        for x in permutations(I,t):
            if any(sum(weights(x[:s]))>2 for s in range(1,t)):continue
            w=weights(x)
            if sum(w)>2:
                stopped+=1
                for h in range(3):killed[h]+=w[h]/falling(n,t)
            elif t==j:
                surv.add(tuple(sorted(x)))
                for h in range(3):live[h]+=w[h]**2/falling(n,t)
            else:
                children=[weights(x+(i,)) for i in I if i not in x]
                for h in range(3):
                    r=[b[h]/w[h] for b in children]
                    assert avg(r)==1
                    g=avg(z*z for z in r)
                    G=min(G,g) if G is not None else g
                    U=max([U or F(0)]+r)
    assert stopped>0 and surv and U>=G>=1
    for h in range(3):
        assert live[h]>=G**j*max(F(0),a[h]-(U/G)**j*killed[h])**2
    # Direct average over ordered pairs vs the row-difference kernel.
    checks=0
    for x in sorted(surv)[::7]:
        J=[i for i in I if i not in x]
        b=[w/B(h,x) for h,w in enumerate(weights(x))]
        val={(i,l):sum(b[h]*v[h][i]*v[h][l] for h in range(3))-1 for i,l in permutations(J,2)}
        total=F()
        for i,l,r,t in permutations(J,4):
            diff=(val[i,r]-val[i,t]-val[l,r]+val[l,t])/4
            kern=sum(b[h]*(rows[h][i]-rows[h][l])*(rows[h][r]-rows[h][t]) for h in range(3))
            assert diff==(H-L)**2/4*kern
            total+=diff*diff
            checks+=1
        assert total/falling(len(J),4)<=avg(z*z for z in val.values())
    print('Stopped prefix: nonempty branches, first hits',stopped,
          'surviving sets',len(surv),'multipliers G,U',G,U,'signed differences',checks)
    for m in [4,8,16,32,64]:
        scores=[F(((5*i+1)%9)-4,4) for i in range(m)]
        for d in [2,4,6]:
            if d>m//2:continue
            z=elementary(scores,d)
            if m<=16 or d==2:assert z==average_product(scores,d)
    # Larger populations with a nontrivial signed lower bound are in verify_frontier.py.
    # Nonvacuous high-mean branch of the Newton induction.
    z=[F(3,4)]*500+[F(1)]*12
    for t in range(1,13):assert elementary(z,t)>=avg(z)*elementary(z,t-1)/2

def rounding():
    cases=0
    for n,k in [(20,10),(40,9),(220,12),(1024,16)]:
        p=F(3,5);q=p+F(1,10*k)
        p0=p+F(k,n)*(q-p)
        for m in [10,15,35]:
            b=10
            states={F(0):F(1)}
            for D in range(12):
                size=b if D else m
                accu=defaultdict(F);ave=0
                for t,w in states.items():
                    x=size*p0-2*t
                    l=x.numerator//x.denominator
                    for c,pr in ((l,1-x+l),(l+1,x-l)):
                        if pr:
                            assert 0<=c<=size
                            accu[c-x]+=pr*w; ave+=c*pr*w
                states=accu
                assert ave==size*p0 and sum(states.values())==1 and len(states)<=2
                assert sum(t*w for t,w in states.items())==0
                N=2**D*(m+b)-b
                assert all((N*p0+t).denominator==1 and abs(t)<1 for t in states)
                frac=(N*p0)%1
                assert sum(t*t*w for t,w in states.items())==frac*(1-frac)<=N*abs(p0-p)
                cases+=1
        for r in range(1,k+1):
            sig=[(w-p0)**2/(p0*(1-p0)) for w in [q]*r+[p]*(n-r)]
            assert sum(sig)==(q-p)**2/(p0*(1-p0))*(r*(1-F(2*k,n))+F(k*k,n))
            assert sum(sig)<=(q-p)**2/(p0*(1-p0))*k*(1-F(k,n))
    print('Shifted auxiliary levels and exact terminal variance checks',cases)
if __name__=='__main__':
    assert __debug__
    print('Slice projection tests row x input',sum(slice_test(n,k,p,q)
        for n in range(4,11) for k in range(2,n//2+1)
        for p,q in [(F(19,32),F(21,32)),(F(1,3),F(4,7))]))
    print('Two-row kernel and orthogonal projection comparisons',sum(block_test(k) for k in range(2,6)))
    prefix_test()
    rounding()
    print('PASS')

