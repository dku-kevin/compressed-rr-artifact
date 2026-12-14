"""Numerical regression for matrix identities only. Requires NumPy."""
import numpy as np
from math import comb
import json

n=128
H,L=21/19,11/13
h=(H+L)/(n-2)
P=np.eye(n)-1/n
gen=np.random.default_rng(20261212)
i,j=np.triu_indices(n,1)
worst=0
cnt=0
def check(a,b):
    global worst
    err=abs(a-b)
    worst=max(worst,err)
    assert err<1e-8,(a,b)
for M in [8,16,32,64]:
    t=M*(1-M/(n-1))
    delta=M/(n-1)
    for w in range(n+1):
        r=n-w
        y=gen.permutation(np.arange(n)<w)
        u=w*r/n
        if w*r:
            Z=np.column_stack([y,gen.standard_normal((n,M-1))])
        else:Z=gen.standard_normal((n,M))
        U=np.linalg.qr(P@Z,mode='reduced')[0]
        A=U@U.T
        B=A-delta*P
        d=np.diag(B)
        e=d[y].sum()
        x=w*M/n+e
        v=L+(H-L)*y
        weights=v[i]*v[j]
        f=2*B[i,j]+h*(d[i]+d[j])
        mix=y[i]!=y[j]
        check(f.sum(),0)
        check((B*B).sum(),t)
        check(np.linalg.norm(B@y-(1-delta)*(P@y)),0)
        s=(1-delta)*(H-L)**2*u+(h*(w*H+r*L-H-L)-(H+L))*(H-L)*e
        check(s,weights@f)
        check((B[i,j]*(d[i]+d[j]))[mix].sum(),-(1-delta)*(1-2*w/n)*e)
        R=U[y].T@U[y]
        check((A[i,j][mix]**2).sum(),x-(R*R).sum())
        cross=x-x*x/M-(2*delta-delta**2)*u/n
        mixed=4*cross-4*h*(1-delta)*(1-2*w/n)*e+h*h*max(w,r)*t
        assert (f[mix]**2).sum()<=mixed+1e-8
        if min(w,r)>=2:
            ew=(H*H+L*L)*(1-delta)*u+(L*L-H*H+h*((w-1)*H*H-(r-1)*L*L))*e
            check(ew,weights[~mix]@f[~mix])
            f[~mix]=ew/weights[~mix].sum()
            assert weights@(f*f)<=H*L*mixed+ew**2/(H*H*comb(w,2)+L*L*comb(r,2))+1e-8
        assert s/weights.sum()-f.min()<1.04
        cnt+=1

# Check full and restricted Gram algebra using nonuniform weights.
num=0
for n0 in (12,32,96):
    for m0 in (4,6,8):
        for _ in range(40):
            y=gen.integers(2,size=(m0,n0))
            v=L+(H-L)*y
            d=gen.dirichlet(np.ones(m0))*gen.uniform(.85,1.15)
            keep=gen.choice(n0,size=n0-2,replace=False)
            y=y[:,keep]
            v=v[:,keep]
            R=v.T@(v*d[:,None])
            P0=np.eye(len(keep))-1/len(keep)
            G=P0@R@P0
            W=(G*G).sum()
            check((G*(R-1)).sum(),W)
            check((H-L)**2*np.sum(((y@G)*y)*d[:,None]),W)
            assert (G**3).sum()>=-1e-9
            assert W*m0>=np.trace(G)**2-1e-9
            num+=1
print(json.dumps(dict(result='PASS',seed=20261212,projectors=cnt,weighted_gram=num,max_abs_error=float(worst),numpy=np.__version__),indent=2))

