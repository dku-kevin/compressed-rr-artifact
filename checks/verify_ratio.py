"""Verify the fixed-k lower coefficients in Part I with rational arithmetic.
The CSV contains rounded displays only. Use run_checks.py to regenerate it in a temporary directory.
"""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import csv
if not __debug__:raise SystemExit("Keep assertions enabled.")
p,q=F(19,32),F(21,32)
H,L=q/p,(1-q)/(1-p)
d=H-1;a=1-L;s=a*d;r=d*d;w=a*d*d
assert a>d and s>r and 0<d<a<1
def upper_root(y,power,mult=10**11):
    assert 0<y<1
    lo,hi=0,mult
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**power*y.denominator>=y.numerator*mult**power:hi=mid
        else:lo=mid
    assert F(hi-1,mult)**power<y<=F(hi,mult)**power
    return F(hi,mult)
def h(t,k):return (1+t)**k-1-k*t
def evaluate(k):
    B=1-q**k-(1-q)**k
    c=lambda j:F(2,3)-q**k/a**j-(1-q)**k/(-d)**j
    alpha=(1-L**k)/(H**k-L**k)
    assert p**k<alpha<p
    cap=(upper_root(alpha/p,k-1)-p)/(1-p)
    assert 0<cap<1
    lm=comb(k,2)*c(2)+sum(comb(k,j)*abs(c(j))*w**(j-2) for j in range(3,k+1))
    assert lm>0 and c(2)>0 and B>F(2,3)
    def coeff(cap):
        bp=B+lm*cap*s**3/h(s,k)
        bm=B+lm*cap*s*r*r/h(-r,k)
        assert bm<=2*bp
        return B/bp
    return k,cap,coeff(F(1)),coeff(cap),1-2*h(a*s,k)/(3*B*h(s,k))
def simple(y):
    if type(y)==int:return str(y)
    return f'{float(y):.13f}'
if __name__=='__main__':
    rows=[evaluate(k) for k in range(10,151)]
    with Path('ratios.csv').open('w',newline='',encoding='utf8') as f:
        wr=csv.writer(f)
        wr.writerow(['k','rho_display','general_ratio','restricted_ratio','tensor_ratio'])
        for row in rows:wr.writerow(map(simple,row))
    for v in [10,12,19,20,40,99,100,150]:print(*map(simple,rows[v-10]))
    low=min(rows,key=lambda t:t[3])
    assert low[0]==20
    assert all(100000*x[3]>99215 for x in rows)
    assert 100000*rows[-1][4]>99318
    for k,displayed in [(10,'0.9992838'),(12,'0.9948554'),(20,'0.9921598'),(64,'0.9938112')]:
        assert rows[k-10][3]>F(displayed)
    print('Minimum',low[0], simple(low[3]),'tail',simple(rows[-1][4]))
    print('PASS')

