"""Verify the fixed-k upper coefficients in Part I with rational log bounds.
The CSV contains rounded displays only. Use run_checks.py to regenerate it in a temporary directory."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache
import csv
from pathlib import Path
from decimal import Decimal as D,getcontext
getcontext().prec=50
if not __debug__:raise SystemExit("Keep assertions enabled.")
def fmt(z):return f'{D(z.numerator)/D(z.denominator):.16f}'
@lru_cache(None)
def log_interval(x,d=8):
    # Use signed odd expansion around 1 with absolute geometric tail.
    assert x>0
    y=(x-1)/(x+1)
    assert abs(y)<F(1,20)
    s=2*sum(y**(2*j+1)/(2*j+1) for j in range(d))
    err=2*abs(y)**(2*d+1)/((2*d+1)*(1-y*y))
    return s-err,s+err
def residual(base,t,B):
    target=base-t
    assert base>0 and target>0
    low,up=log_interval(target/base)
    lo=target*low+t-t*t/(2*B)
    hi=target*up+t-t*t/(2*B)
    # Compact denominator for accumulation, round outwards
    den=10**48
    return F((lo*den)//1,den),-F((-hi*den)//1,den)
def certify(k,p,q,amp,U):
    H=q/p;L=(1-q)/(1-p);a=1-L;d=H-1
    c2=F(2,3)-q**k/a**2-(1-q)**k/d**2
    lower,upper=L**k,H**k
    s=a*d;B=1-q**k-(1-q)**k
    cap=(1-lower)/(upper-lower)
    assert 0<amp<min(p,1-p)
    assert ((p+amp)**k+(p-amp)**k)/2 < cap
    assert ((1-p+amp)**k+(1-p-amp)**k)/2 < 1-cap
    logterms={}
    for j in range(2,k+1):
        t=(-(H-L)*amp)**j
        m=B+(1-q**k/a**j-(1-q)**k/(-d)**j)*t
        assert m>0 and L/H<(m-t)/m<H/L
        assert L<1/(1+t)<H
        logterms[j]=[residual(1+t,t,F(1)),residual(m,t,B)]
    A=lambda r:((1+s)**r-1-r*s)/(2*(B if r==k else 1))
    for r in range(1,k+1):
        lo,hi=(sum((comb(r,j)*logterms[j][int(r==k)][i] for j in range(2,r+1)),F(0)) for i in [0,1])
        assert hi>=lo
        if r==k:
            assert hi<0 and A(k)+hi/2 < U*A(k)
        else:
            assert A(r)+max(F(0),hi)<U*A(k)
    if q==F(21,32):assert c2>0
    if q==F(261,400):
        assert F('-.004880')<c2<F('-.004879')
        assert F('-.000003619')<lo/A(k)<=hi/A(k)<F('-.000003618')
    assert F(0)<U<1
    print('k=',k,'p=',p,'q=',q,'amp=',amp,'c2=',fmt(c2),'U/A=',fmt(lo/A(k)),fmt(hi/A(k)),'ratio <',fmt(U),flush=True)
    return [k,p,q,amp,fmt(c2),fmt(lo/A(k)),fmt(hi/A(k)),fmt(U)]
def check_characters():
    # The zero address is excluded so that the nonconstant signs have
    # the same mean over J at every address, even after mask selection.
    D = 16
    addresses = [b for b in range(1,D) if b not in (4,9)]
    M = len(addresses)
    signs = [[(-1)**((j&b).bit_count()) for b in addresses] for j in range(1,D)]
    centered = [[s-F(sum(row),M) for s in row] for row in signs]
    for i in range(M):
        assert sum(row[i] for row in signs)==-1
        assert sum(row[i] for row in centered)==0
        for j in range(M):
            assert sum(row[i]*row[j] for row in centered) == D*(int(i==j)-F(1,M))
    print('Nonzero-address means and covariances verified for D=16, M=13.')

def main():
    check_characters()
    p=F(19,32);q=F(21,32)
    tests=[(10,F(261,400),F(36,100),F('0.9999982')),(10,q,F('.36'),F('0.9999447')),(12,q,F('.35'),F('0.999598')),(20,q,F('.338'),F('0.999493')),(64,q,F('.32'),F('0.999718'))]
    with Path('walsh.csv').open('w',newline='',encoding='utf8') as fp:
        w=csv.writer(fp)
        w.writerow(['k','p','q','amplitude','c2_display','residual_ratio_low_display','residual_ratio_high_display','strict_ratio_bound'])
        for k,t,amp,U in tests:w.writerow(certify(k,p,t,amp,U))
    print('PASS')
if __name__=='__main__':main()

