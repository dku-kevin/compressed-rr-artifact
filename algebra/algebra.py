"""Check the Rao and anchor moment identities on finite examples."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
import json


def subsets(a):
    for r in range(len(a)+1):
        yield from combinations(a,r)


# p=1/3, q=2/3. The integers V and Z represent twice v_i and z_i.
def V(y,i):
    return 4 if y>>i & 1 else 1


def Z(y,i):
    return V(y,i)-2


def anchor_test(k):
    a,m=2,6
    n=m+k*a
    # A five-point positive measure. Normalize via the uniform k-set mixture Z.
    law=[(y&((1<<n)-1),w) for y,w in
         [(0x132A,2),(0xB4D6,3),(0x369B,5),(0x8AB1,7),(0x536C,11)]]
    assert len({y for y,w in law})==len(law)
    moments={x:sum(w*prod(V(y,i) for i in x) for y,w in law)
             for x in combinations(range(n),k)}
    norm=F(sum(moments.values()),len(moments))
    # r_x=(moments[x]-norm)/norm. Use scaled integer errors below.
    error={x:z*norm.denominator-norm.numerator for x,z in moments.items()}
    assert sum(error.values())==0
    counts=Counter()
    # Vary the slots deterministically. These checks are pointwise in Pi.
    for order in (list(range(n)),list(reversed(range(n))),
                  [i for j in (1,0) for i in range(j,n,2)]):
        main=order[:m]
        blocks=[order[m+i*a:m+(i+1)*a] for i in range(k)]
        av=[[sum(Z(y,i) for i in b) for b in blocks] for y,w in law]
        def mixed(j,f):
            u,v=j//2,(j+1)//2
            def energy(t):
                vectors=[[prod(Z(y,i) for i in b) for y,w in law]
                         for b in combinations(main,t)]
                return sum(sum(w*x[h]*z[h] for h,(_,w) in enumerate(law))**2
                           for x in vectors for z in vectors)
            left=sum(sum(w*f[h]*prod(Z(y,i) for i in b)
                         for h,(y,w) in enumerate(law))**2
                     for b in combinations(main,j))
            assert left**2<=max(map(abs,f))**4*energy(u)*energy(v)
            counts["mixed_square_bounds"]+=1
        for r in (2,4):
            for omitted in subsets(range(r)):
                for extra in subsets(range(r,k)):
                    coeff=[(-1)**len(omitted)*prod(z[i] for i in omitted+extra)
                           for z in av]
                    mixed(r-len(omitted),coeff)
            for U in combinations(main,r):
                signed=direct=expanded=0
                for b in product(*blocks):
                    for omitted in subsets(range(r)):
                        chosen=tuple(sorted([b[i] if i in omitted else U[i]
                                             for i in range(r)]+list(b[r:])))
                        assert len(set(chosen))==k
                        signed+=(-1)**len(omitted)*error[chosen]
                        counts["signed_terms"]+=1
                    direct+=sum(w*prod(V(y,U[i])-V(y,b[i]) for i in range(r))
                                *prod(V(y,i) for i in b[r:]) for y,w in law)
                folded=sum(w*prod(a*Z(y,U[i])-av[h][i] for i in range(r))
                           *prod(2*a+av[h][i] for i in range(r,k))
                           for h,(y,w) in enumerate(law))
                for omitted in subsets(range(r)):
                    for extra in subsets(range(r,k)):
                        expanded+=sum(w*(-1)**len(omitted)
                                      *prod(av[h][i] for i in omitted+extra)
                                      *prod(a*Z(y,U[i]) for i in range(r) if i not in omitted)
                                      *(2*a)**(k-r-len(extra))
                                      for h,(y,w) in enumerate(law))
                assert signed==direct*norm.denominator and direct==folded==expanded
                counts["anchor_identities"]+=1
                counts["nonzero_anchor_values"]+=int(direct!=0)
        for d in (1,2):
            coords=list(combinations(main,d))
            dim=len(coords)
            mat=[[sum(w*prod(Z(y,i) for i in x+z) for y,w in law)
                  for z in coords] for x in coords]
            # With Z=2z the variance of a coordinate is 2.
            center=sum(w for y,w in law)*2**d
            residual=sum((v-(center if i==j else 0))**2
                         for i,row in enumerate(mat) for j,v in enumerate(row))
            trace=sum(mat[i][i] for i in range(dim))
            M=len(law)
            assert residual*M*dim>=trace**2*(dim-M)
            counts["rank_residual_bounds"]+=1
    return dict(n=n,k=k,block_size=a,main_slots=m,measure_points=len(law),
                nu_multiplier=str(F(2**k)/norm),**counts)


def rao_test(k):
    n=2*k
    t=k//2
    family=[u for u in subsets(range(n)) if len(u)-(k%2 and 0 in u)<=t]
    dim=len(family)
    expected=(1+k%2)*sum(comb(n-k%2,j) for j in range(t+1))
    assert dim==expected and all(len(set(u+v))<=k for u in family for v in family)
    ys=range(1<<n)
    # Three integer measures with common denominator 3**n:
    # Q, evaluation at v=0 via signed Bernoulli(-1/3), and a nonsymmetric
    # signed perturbation annihilating all functions of at most k coordinates.
    Q=[2**(n-y.bit_count()) for y in ys]
    origin=[(-1)**y.bit_count()*4**(n-y.bit_count()) for y in ys]
    parity=[(-1)**y.bit_count() if y<1<<(k+1) else 0 for y in ys]
    vec=[[prod(V(y,i) for i in u) for y in ys] for u in family]
    # Gram entries for Q + (mass-1)*origin + parity, checked coefficientwise.
    entries=0
    for i,u in enumerate(family):
        for j in range(i,dim):
            v=family[j]
            degree=len(u)+len(v)
            common=len(set(u)&set(v))
            raw=[x*z for x,z in zip(vec[i],vec[j])]
            assert sum(x*z for x,z in zip(raw,Q))==3**n*2**(degree-common)*3**common
            diagonal=(-1)**len(u) if i==j else 0
            assert sum(x*z for x,z in zip(raw,origin))==3**n*2**degree*diagonal
            assert sum(x*z for x,z in zip(raw,parity))==0
            entries+=1
    # At mass 3/2 use the signed functional and the square of an explicit
    # polynomial, scaled to integer units. k=2 uses a singular-mass null vector.
    law=[2*q+o+2*h for q,o,h in zip(Q,origin,parity)]
    assert sum(law)==3*3**n
    coef=[(int(u==(0,))-int(u==(1,)) if k==2 else (i*7+3)%11-5)
          *2**(t+k%2-len(u)) for i,u in enumerate(family)]
    sq=[sum(coef[i]*v[y] for i,v in enumerate(vec))**2 for y in ys]
    integral=sum(v*w for v,w in zip(sq,law))
    if k==2:
        assert integral==0
    shells=[F(sum(sq[y] for y in ys if y.bit_count()==j),comb(n,j))
            for j in range(n+1)]
    assert integral==sum(shells[y.bit_count()]*law[y] for y in ys)
    assert any(shells) and all(s>=0 for s in shells)
    assert shells.count(0)<=k
    diff=shells
    for _ in range(k+1):
        diff=[x-y for x,y in zip(diff[1:],diff)]
    assert not any(diff)
    return dict(n=n,k=k,family=dim,gram_entries_per_coefficient=entries,
                mass="3/2",shells=n+1,zero_shells=shells.count(0),
                null_polynomial_tested=(k==2))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    print(json.dumps({"scope":"Finite moment identities with anchor blocks of size two.",
                      "anchors":[anchor_test(k) for k in (4,5)],
                      "rao":[rao_test(k) for k in range(2,6)],"result":"PASS"},indent=2))
