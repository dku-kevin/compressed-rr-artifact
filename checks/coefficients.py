from fractions import Fraction as F
from math import comb
import csv
p,q=F(19,32),F(21,32)
a,d=(q-p)/(1-p),(q-p)/p
s=a*d
r=min(a*a,d*d)
tau=max(a,d)
m=tau*r
def calculate(k):
    B=1-q**k-(1-q)**k
    h=lambda x:(1+x)**k-1-k*x
    c=lambda j:F(2,3)-q**k/a**j-(1-q)**k/(-d)**j
    simple=q**k*(1-a*a)**(k-2)-F(2,3)*a*a
    assert (simple>=0)==(k<=9)
    assert (c(2)>0)==(k>=10)
    lam=max(0,comb(k,2)*c(2)+sum(comb(k,j)*abs(c(j))*m**(j-2) for j in range(3,k+1)))
    bp=B+lam*s**3/h(s)
    bm=B+lam*s*r**2/h(-r)
    cert=B/bp
    assert bm<=2*bp
    tensor=1-F(2,3)/B*h(tau*s)/h(s)
    if k==100:
        assert tensor>F(99059,100000) and B>F(2,3)
    assert cert>F(99035,100000), (k, float(cert))
    return [k,*[format(float(x),'.15g') for x in (simple,c(2),bm/bp,cert,tensor if B>=F(2,3) else 0)], cert.numerator,cert.denominator]
if __name__=='__main__':
    rows=[calculate(k) for k in range(2,101)]
    assert min(rows[8:-1],key=lambda row:F(row[-2],row[-1]))[0]==20
    with open('fixed_k.csv','w',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(['k','small_gap_margin','c2','Bminus_over_Bplus','lower_ratio','tensor_ratio_or_zero','ratio_num','ratio_den'])
        w.writerows(rows)
    print('All rational checks passed. Minimum over k=10..99',min((float(row[4]),row[0]) for row in rows[8:-1]))
    print('Endpoint k=100',rows[-1][:6])
    for row in rows:
        if row[0] in [9,10,12,20,64]:print(row[:6])

