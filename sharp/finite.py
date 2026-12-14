"""Exact rational lower certificate in bits, k=2. No third-party packages."""
from fractions import Fraction as F
from math import comb
import csv

n=128
N=comb(n,2)
p,q=F(19,32),F(21,32)
H,L=q/p,(1-q)/(1-p)
g=H-L
h=(H+L)/(n-2)
LN2UP=F(693147180559946,10**15)
assert sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(20))+F(9,4*3**41)<LN2UP
assert sum(comb(n,w)*p**w*(1-p)**(n-w) for w in range(n+1))==1

def quad_min(fn,lo,hi):
    # Recover the coefficients of the quadratic exactly.
    b=(fn(1)-fn(-1))/2
    a=fn(1)-fn(0)-b
    opts=[lo,hi]
    if a>0: opts.append(max(lo,min(hi,-b/(2*a))))
    x=min(opts,key=fn)
    return x,fn(x)

def prove(m,save=False):
    delta=F(m,n-1)
    t=m*(1-delta)
    lam={8:F(210,1000),16:F(110,1000),32:F(50,1000),64:F(18,1000)}[m]
    K=F(26,25)
    assert 0<lam*K<3
    factor=lam**2/(2*(1-lam*K/3))
    total=F(0)
    rec=[]
    for w in range(n+1):
        r=n-w
        pw=comb(n,w)*p**w*(1-p)**r
        u=F(w*r,n)
        emin=max(0,m-r)-F(w*m,n)
        emax=min(w,m)-F(w*m,n)
        c=(h*(w*H+r*L-H-L)-(H+L))*g
        def signal(e): return (1-delta)*g*g*u+c*e
        assert max(signal(emin),signal(emax))/(N*L**2)+1+2*h<=K
        def cost(e):
            if min(w,r)<2:
                return N*H*H*(1+2*delta/n+2*h)**2
            x=F(w*m,n)+e
            cross=x-x*x/m-(2*delta-delta**2)*u/n
            mixed=4*cross-4*h*(1-delta)*(1-F(2*w,n))*e+h*h*max(w,r)*t
            ext=(H*H+L*L)*(1-delta)*u
            slope=L*L-H*H+h*((w-1)*H*H-(r-1)*L*L)
            return H*L*mixed+(ext+slope*e)**2/(H*H*comb(w,2)+L*L*comb(r,2))
        z,v=quad_min(lambda e:lam*signal(e)-factor*cost(e),emin,emax)
        assert v==lam*signal(z)-factor*cost(z)
        total+=pw*v
        rec.append([w,str(pw),str(emin),str(emax),str(z),str(v)])
    if save:
        with open(f"weights{m}.csv","w",encoding="ascii",newline="") as f:
            wr=csv.writer(f)
            wr.writerow(["weight","prob_Q","lower_e","upper_e","minimizer_e","minimum"])
            wr.writerows(rec)
    bound=total/(N*LN2UP)
    floors={8:37199380,16:17619854,32:6704349,64:1424857}
    assert bound>F(floors[m],10**12)
    return total,K,lam,bound

if __name__=="__main__":
    import json
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    print(json.dumps({m:int(prove(m,True)[-1]*10**12) for m in (8,16,32,64)}))
