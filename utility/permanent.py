"""One fixed sparse input and a memoized 128-bit permanent RAPPOR response."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb,factorial
from pathlib import Path
import sys


HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'five_bit'))
from independent import fixed_address

P,Q=F(3,8),F(5,8)
H,L=Q/P,(1-Q)/(1-P)
B,A=L**2,H**2
N,DEG=128,8
SIZE=N*(N+1)//2
GRID=10**48
UNIT=10**15
LOG_GRID=1<<80


def ceil_div(x,y):
    return -((-x)//y)


def log_fixed(num,den,terms=21):
    """Bound ln(num/den) with directed rounding of the atanh series."""
    a,b=abs(num-den),num+den
    assert 3*a<=b
    lo=a*LOG_GRID//b; hi=ceil_div(a*LOG_GRID,b)
    lo2=lo*lo//LOG_GRID; hi2=ceil_div(hi*hi,LOG_GRID)
    total_lo=total_hi=0
    for j in range(terms):
        total_lo += lo//(2*j+1)
        total_hi += ceil_div(hi,2*j+1)
        lo=lo*lo2//LOG_GRID; hi=ceil_div(hi*hi2,LOG_GRID)
    tail=ceil_div(18*LOG_GRID,8*(2*terms+1)*3**(2*terms+1))
    l,r=2*total_lo,2*total_hi+tail
    return (l,r) if num>=den else (-r,-l)


LN2=tuple(F(t,LOG_GRID) for t in log_fixed(2,1))


def ln(x):
    power=0
    while x>2: x/=2; power+=1
    while x<F(1,2): x*=2; power-=1
    lo,hi=(F(t,LOG_GRID) for t in log_fixed(x.numerator,x.denominator))
    off=sorted([power*z for z in LN2])
    return lo+off[0],hi+off[1]


def integral_log(rows):
    # rows: probability coefficient, positive argument. Sum before dividing by ln2.
    lo=hi=F(0)
    for weight,x in rows:
        l,u=ln(x); lo+=weight*l; hi+=weight*u
    return lo/LN2[1],hi/LN2[0]


def ceilq(x):return -((-x.numerator)//x.denominator)
def grid(x): return x*GRID//1,ceilq(x*GRID)
def scale(z,a):
    x,y=z
    return (a*x,a*y) if a>=0 else (a*y,a*x)
def pack(z):
    l,h=z
    return [l*UNIT//1,ceilq(h*UNIT)]


def native_prr():
    mean_r=F(N*N,SIZE)
    base_kl=integral_log([(Q,H),(1-Q,L)])
    rows=[]
    for t in range(N+1):
        s=t*H+(N-t)*L
        z=(s+(s*s-t*H**2-(N-t)*L**2)/2)/SIZE
        mass=comb(N,t)*P**t*(1-P)**(N-t)
        rows.append((mass*z,z))
    penalty=integral_log(rows)
    return mean_r*base_kl[0]-penalty[1],mean_r*base_kl[1]-penalty[0]


def bit_channel(m):
    rows=[]
    for t in range(m+1):
        b0=F(comb(m,t),2**m)
        b1=F(comb(m,t)*3**t,4**m)
        rows.append(((1-P)*b0+P*b1,(1-Q)*b0+Q*b1))
    assert all(sum(row[i] for row in rows)==1 for i in (0,1))
    return rows


def multiply(a,b):
    out=defaultdict(lambda:[0,0])
    for (i,j),(al,ah) in a.items():
        for (u,v),(bl,bh) in b.items():
            if i+u+2*(j+v)>2*DEG:continue
            val=out[i+u,j+v]
            prod=(al*bl,al*bh,ah*bl,ah*bh)
            val[0]+=min(prod)//GRID; val[1]+=-((-max(prod))//GRID)
    return out


def moments(rows):
    # E[(sum u)^a (sum u²)^b] via the bivariate exponential generating function.
    one=[[0,0] for _ in range(2*DEG+1)]
    for q0,q1 in rows:
        u=q1/q0-1
        for i in range(len(one)):
            l,r=grid(q0*u**i)
            one[i][0]+=l; one[i][1]+=r
    one[0]=[GRID,GRID];one[1]=[0,0]
    poly={}
    for j in range(DEG+1):
        for i in range(2*(DEG-j)+1):
            lo,hi=one[i+2*j];f=factorial(i)*factorial(j)
            poly[i,j]=(lo//f,-((-hi)//f))
    for _ in range(7): poly=multiply(poly,poly)
    out=[]
    for s in range(DEG+1):
        lo=hi=F(0)
        for b in range(s+1):
            for j in range(b+1):
                a=s+b-2*j
                coef=(F(comb(s,b)*comb(b,j)*(-1)**j*factorial(a)*factorial(j),GRID)
                      *F(N,SIZE)**(s-b)*F(1,2*SIZE)**b)
                l,r=scale(poly[a,j],coef);lo+=l;hi+=r
        out.append((lo,hi))
    return out


def observations(m):
    rows=bit_channel(m)
    per=integral_log((q1,q1/q0) for q0,q1 in rows)
    powers=moments(rows)
    low=high=F(0)
    for j in range(2,DEG):
        l,r=scale(powers[j],F((-1)**j,j*(j-1)));low+=l;high+=r
    assert powers[-1][0]>=0
    # Derivative of order DEG of z ln z is (DEG-2)!/z^(DEG-1) for even DEG.
    mean_lo=(low+powers[-1][0]/(DEG*(DEG-1)*A**(DEG-1)))/LN2[1]
    mean_hi=(high+powers[-1][1]/(DEG*(DEG-1)*B**(DEG-1)))/LN2[0]
    factor=F(N*N,SIZE)
    obs=(factor*per[0]-mean_hi,factor*per[1]-mean_lo)
    if m<=2:
        v=F(0); vh=F(0)
        def multiset_hist(n, bins):
            if bins==1:
                yield (n,)
                return
            for count in range(n+1):
                for rest in multiset_hist(n-count,bins-1): yield (count,)+rest
        ratios=[q1/q0 for q0,q1 in rows]
        for hist in multiset_hist(N,len(rows)):
            s=sum(c*w for c,w in zip(hist,ratios))
            z=(s+(s*s-sum(c*w*w for c,w in zip(hist,ratios)))/2)/SIZE
            remain=N; m0=F(1)
            for c,(q0,_) in zip(hist,rows):
                m0*=comb(remain,c)*q0**c;remain-=c
            l,h=ln(z); v+=m0*z*l;vh+=m0*z*h
        tightened=factor*per[0]-vh/LN2[0],factor*per[1]-v/LN2[1]
        assert obs[0]<=tightened[0]<=tightened[1]<=obs[1]
        obs=tightened
    r0=rows[0][1]/rows[0][0]; rlast=rows[-1][1]/rows[-1][0]
    eps=tuple(2*t for t in ln(rlast/r0))
    return obs,eps


def run():
    data=(HERE.parent/'data/permanent.bin').read_bytes()
    masks=[int.from_bytes(data[i:i+4],'little') for i in range(0,len(data),4)]
    info=fixed_address(masks,32,P,Q,0)
    extra=info['gap']
    assert extra==fixed_address(masks,32,P,Q,15)['gap']
    prr=native_prr()
    expr={}
    for m in [1,2,4,8,16,32,64,128,256]:
        native,eps=observations(m)
        intrinsic=(max(F(0),prr[0]-native[1]),max(F(0),prr[1]-native[0]))
        total=(intrinsic[0]+extra[0],intrinsic[1]+extra[1])
        expr[m]=dict(I_historical_IRR=pack(native),historical_pure_epsilon=pack(eps),
                     raw_PRR_extra=pack(intrinsic),compressed_PRR_total_extra=pack(total))
    return dict(unit='1e-15: bits except eps is natural log; endpoints outward',
                bank_sha256=sha256(data).hexdigest(),native_PRR_information=pack(prr),
                encoding_only_extra=pack(extra),encoding_simulator_KL=pack(info['log_simulator']),
                instantaneous_limits_as_m_tends_to_infinity=dict(raw_PRR_extra=0,compressed_PRR_extra=pack(extra)),
                observations=expr)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
