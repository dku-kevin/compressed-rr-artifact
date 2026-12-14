"""Recompute the numerical examples in Parts K and L. Python 3.11+."""
from fractions import Fraction as F
from math import comb, log, exp, sqrt, factorial
if not __debug__:
    raise RuntimeError("Enable assertions.")
p,q=F(19,32),F(21,32)
H,L=q/p,(1-q)/(1-p)
u,lo=H**2,L**2
assert F(217,121)==u/lo*F(11191,10647)
assert u+lo<2 and (2-lo)/(2-u)<u/lo
assert u-lo<1
print("PASS privacy ratios and one-bit output rule.")
def prob(w,n=128):
    return comb(n,w)*p**w*(1-p)**(n-w)
def B(m):
    return comb(m-1,(m-1)//2)
for n,m,upper in [(128,5,12),(1024,8,20),(4096,11,24),(65536,15,32)]:
    boundary=(0,1,n-1,n)
    target=lo+(u-lo)*p-sum(prob(w,n)*(lo+(u-lo)*F(w,n)) for w in boundary)
    rhs=n*(target-1)/(u-lo)
    assert B(m-1)<rhs<=B(m)
    if n!=128:
        assert (n+comb(n,2)-1).bit_length()==upper
    else:
        assert 32*128==2**upper
    print(n,"threshold %.5f"%float(rhs),"first M",m,"private bits >=", (m-1).bit_length(),
          "equivalence bits",n.bit_length(),upper)
def bounds(w):
    v=[H**j*L**(r-j) for r in (1,2) for j in range(max(0,r+w-128),min(w,r)+1)]
    return min(v),max(v)
difference=F(0)
for w in range(129):
    v,V=bounds(w)
    assert V==(u if w>=2 else H if w==1 else L)
    if 2<=w<=126:
        assert v*u==V*lo
    difference+=prob(w)*(v*u/lo-V)
assert 0<difference<F('2.113e-28')
assert 2*difference<F('1.2e-27')  # ln(2) > 1/2
print("PASS excess leakage sum before logarithm <=",format(float(difference),".12g"))
def mixed(p,q,j):
    z=F(j,32)
    return (1-z*(q/p)**2-(1-2*p+z)*((1-q)/(1-p))**2)/(2*(p-z))
for j in range(6,18):
    assert lo<=mixed(p,q,j)<H
assert mixed(p,q,18)<lo
assert 2**41<F(5,4)**128<2**42
assert (2**128-1).bit_length()==128
assert 2**13<128+comb(128,2)<=2**14
assert (factorial(128)-1).bit_length()==717
print("PASS fixed table likelihood maxima, support and width calculations.")
# Diagnostic scales and floating-point approximations, separate from certificates.
def scale(p,q):
    return float(10**6*(q-p)**4/(4*p**2*(1-p)**2*q*(1-q)))/log(2)
star=scale(p,q)
assert .61<32*7.99388/star<32*9.43075/star<.72
assert F('9.43075')/F('7.99388')<F(118,100)
print("A*/M in microbits at M = 8,16,32,64:",*[round(star/m,2) for m in (8,16,32,64)])
print("PRR, A*/32 in microbits",scale(F(3,8),F(5,8))/32)
for eps in (1,2,4):
    a=1/(1+exp(eps/4))
    print("symmetric eps",eps,"A*/32 in microbits",scale(a,1-a)/32)
b=float(p)*exp(2)/(1-float(p)+float(p)*exp(2))
assert mixed(float(p),b,16)<0
print("fixed p, eps=4",b,mixed(float(p),b,16))
for value,gain,upper in [(10.93724,.579064,.00194694),(10.98869,.608515,.00195151)]:
    cap=sqrt(log(2)*value/2e6)
    assert cap<upper
    print("risk cap and ratio to gain",cap,cap*1e6/gain)
print("PASS")
