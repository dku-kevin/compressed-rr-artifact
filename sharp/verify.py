"""Exact finite checks of the pairwise correction and mask covariance."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod
import json


def pairwise():
    # Asymmetric, row-exchangeable fixture. Group ordered tables into
    # histograms. This illustrative G is not a Bennett tail assertion.
    n, M = 4, 16
    Y = range(1 << n)
    H, L = F(11, 10), F(9, 10)
    base = [1]*M
    hist = [base]
    # Each modified histogram has one repeated row, hence half the
    # multinomial weight of the initial table. Suppress the common factor.
    mass = [F(2)]
    for y in Y:
        for delta in ([1,3] if y%2 else [1]):
            h = base.copy()
            h[y] += 1
            h[(y+delta)%M] -= 1
            hist.append(h)
            mass.append(F(1))
    # a, a2 are the conditional good probabilities, divided by the same
    # common factor as mass. Factors cancel in joint probabilities.
    a = [sum(w*h[y] for h,w in zip(hist,mass)) for y in Y]
    a2 = [[sum(w*h[y]*(h[z]-(y==z)) for h,w in zip(hist,mass))*M/(M-1)
           for z in Y] for y in Y]
    assert min(map(min,a2))>0 and len(set(a))>1
    assert all(sum(a2[y])/M == a[y] for y in Y)
    state = [w*sum(h[y]/a[y] for y in Y)/M for h,w in zip(hist,mass)]
    assert sum(state)==1
    inputs = [(j,) for j in range(n)] + list(combinations(range(n),2))
    maxres, maxcorr, mindens, maxdens, maxchi = 0,0,2,0,0
    for x in inputs:
        v = [prod(H if y>>i&1 else L for i in x) for y in Y]
        ix = [y for y in Y if L**2 < v[y] < H**2]
        b = sum(v[y] for y in ix)/M
        es = [sum(h[y]*(1-v[y])/a[y] for y in Y)/M for h in hist]
        bs = [sum(h[y]*v[y]/a[y] for y in ix)/M for h in hist]
        ds = [e/B for e,B in zip(es,bs)]
        m = [sum(w*h[y]*d for h,w,d in zip(hist,mass,ds))/a[y] for y in Y]
        assert sum(m[y]*v[y] for y in ix)==0
        maxres = max(maxres,max(abs(m[y]) for y in ix))
        out, chi, direct, pairenergy = [F(0)]*M,F(0),F(0),F(0)
        for h,w,d,ps,B in zip(hist,mass,ds,state,bs):
            total, balanced = F(0),F(0)
            direct += w*B*d**2
            for y in Y:
                if not h[y]:
                    continue
                ref = w*h[y]/(M*a[y])
                c = F(0)
                if y in ix:
                    pi = {z:(h[z]-(z==y))*a[y]*v[z]/((M-1)*b*a2[y][z])
                          for z in ix}
                    P = sum(pi[z]*(m[z]-m[y]) for z in ix)
                    pairenergy += ref*v[y]*sum(pi[z]*(m[z]-m[y])**2 for z in ix)
                    maxcorr=max(maxcorr,abs(P))
                    balanced+=ref*v[y]*P
                    c=d+P
                den=v[y]*(1+c)
                assert L**2<=den<=H**2
                mindens,maxdens=min(mindens,den),max(maxdens,den)
                total+=ref*den
                out[y]+=ref*den
                chi+=ref*v[y]*c**2
            assert balanced==0 and total==ps
        assert all(out[y]==v[y]/M for y in Y)
        assert pairenergy==2*sum(v[y]*m[y]**2 for y in ix)/M
        assert direct<=chi<=(1+6/b)*direct
        maxchi=max(maxchi,chi)
    assert maxres and maxcorr
    return dict(n=n,M=M,histograms=len(hist),input_count=len(inputs),
                distinct_a=len(set(a)),distinct_a2=len(set(sum(a2,[]))),
                max_residual=str(maxres),max_pair_term=str(maxcorr),
                density_range=[str(mindens),str(maxdens)],max_chi_exact=str(maxchi))


def balanced(p,q,M):
    # For r=2 use the exact hypergeometric overlap law of two independently
    # chosen uniform masks. This is before conditioning on bank quality.
    H,L=q/p,(1-q)/(1-p)
    delta=(H-L)**2*p*(1-p)
    g=1+delta
    m=int(M*p)
    theta=M*p-m
    types=[(m,1-theta),(m+1,theta)]
    first,second,total,count=F(0),F(0),F(0),0
    for (s,ws),(t,wt) in product(types,repeat=2):
        if not ws*wt:
            continue
        for j in range(max(0,s+t-M),min(s,t)+1):
            prob=ws*wt*comb(s,j)*comb(M-s,t-j)/comb(M,t)
            e=1-(j*H**2+(s+t-2*j)*H*L+(M-s-t+j)*L**2)/M
            first+=prob*e
            second+=prob*e**2
            total+=prob
            count+=1
    c=1-delta/(M-1)+(H-L)**2*theta*(1-theta)/(M*(M-1))
    assert total==1 and first==0
    assert second==(g**2-1)/M+F(M-1,M)*(c**2-1)
    # An independent expansion with a nonnegative finite-size remainder.
    h=(H-L)**2*theta*(1-theta)
    assert M*second == delta**2 + 2*h/M+(delta-h/M)**2/(M-1)
    assert (g-1)/M+F(M-1,M)*(c-1)==h/M**2
    return count, theta == 0


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    params=[(F(1,3),F(2,3)),(F(19,32),F(21,32)),(F(3,4),F(9,10))]
    tests=[balanced(p,q,M) for p,q in params for M in [*range(3,65),127,128,257,512]]
    print(json.dumps(dict(
        scope="Exact finite identities only. Asymmetric fixture event and unconditional mask moments.",
        direct=pairwise(),mask_parameter_cases=len(tests),
        integral_weight_cases=sum(integer for _,integer in tests),
        overlap_cases=sum(n for n,_ in tests),result="PASS"),indent=2))
