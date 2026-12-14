"""Rigorous scale-sensitive bound on an exact 128-table public protocol.
Only fractions and integers are used. The default run checks the bundled scale-transfers.json. An explicit third path writes a fresh copy.
Usage: python -B verify_scales.py [cut.json [scale-potentials.json [out.json]]]
"""
from fractions import Fraction as F
from math import lcm,comb
from pathlib import Path
from itertools import combinations
import json,sys,hashlib
if not __debug__:raise SystemExit('Assertions required')
here=Path(__file__).resolve().parent
def file(n,default):return Path(sys.argv[n]) if len(sys.argv)>n else here/default
source,pots,dest=file(1,'cut.json'),file(2,'scale-potentials.json'),file(3,'scale-transfers.json')
def digest(f):print(f.name,hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)
digest(source);digest(pots)
W=json.loads(source.read_bytes());P=json.loads(pots.read_bytes())
N=8128
H,L=F(21,19),F(11,13)
h,l,b=H**2,L**2,H*L
K=range(6,16)
m={k:38-2*k for k in K}
c={k:(32-k*h-(k-6)*l)/m[k] for k in K}
Z=[comb(w,2)*h+comb(128-w,2)*l+w*(128-w)*b for w in range(129)]
S=lcm(b.denominator,*(m[k]*a.denominator for k in K for a in (h,l,c[k])))
Hc={k:int(h*S/m[k]) for k in K}
Lc={k:int(l*S/m[k]) for k in K}
Cc={k:int(c[k]*S/m[k]) for k in K}
C={k:Cc[k]*m[k] for k in K}
B=int(b*S)
for k in K:
    assert Hc[k]*m[k]==h*S and Lc[k]*m[k]==l*S and C[k]==c[k]*S
    assert k*h+(k-6)*l+m[k]*c[k]==32
scale=P['scale']
assert type(scale)==int and scale>0
assert len(W)==128 and sum(F(p) for p,_ in W)==1
hist=[F(0)]*129
avg=[F(0)]*129
tables=[]
for (p,cols),x,a in zip(W,P['x'],P['a'],strict=True):
    p=F(p)
    assert p>0 and len(cols)==128 and all(type(v)==int and 0<=v<1<<32 and v.bit_count()==19 for v in cols)
    assert len(x)==len(a)==32 and all(type(t)==int for t in x+a)
    w=[sum(v>>r&1 for v in cols) for r in range(32)]
    assert 76 in w
    for u,i in zip(w,a):
        hist[u]+=p
        avg[u]+=p*i
    tables.append((p,cols,w,x,a))
assert hist==[F(32*comb(128,u)*19**u*13**(128-u),32**128) for u in range(129)]
shift=[v/g/scale for v,g in zip(avg,hist)]
A=lcm(scale,*(v.denominator for v in shift))
T=A*S
print('rational scale denominator bits',A.bit_length(),flush=True)
def lookup(values):
    out=[]
    for b0 in range(0,32,8):
        v=[0]
        for j in range(b0,b0+8):v+=[q+values[j] for q in v]
        out.append(v)
    def fetch(y):
        return out[0][y&255]+out[1][(y>>8)&255]+out[2][(y>>16)&255]+out[3][y>>24]
    return fetch
def pos(y):
    while y:
        t=y&-y
        yield t.bit_length()-1
        y-=t
box=10**31
def up(x):return F(-((-x*box)//1),box)
def show(x,d=16,upper=False):
    q=x*10**d
    k=-((-q)//1) if upper else q//1
    return ('-' if k<0 else '')+str(abs(k)//10**d)+'.'+str(abs(k)%10**d).zfill(d)
def report(title,lo,hi):
    assert lo<=hi
    print(title,'[',show(lo),',',show(hi,upper=True),']')
residual=[F(0)]*129
match=[F(0)]*129
hubmass=[F(0)]*129
coeff={k:F(0) for k in K}
linear={k:F(0) for k in K}
lower=upper=mglo=mghi=dsq=0
amin=amax=A
mindensity=1
maxdensity=0
maxratio=0

Ncells=0
for j,(p,cols,w,x,a) in enumerate(tables):
    x=[t*(A//scale) for t in x]
    aa=[v*(A//scale)-int(shift[u]*A) for v,u in zip(a,w)]  # A*alpha
    am=[A+v for v in aa]
    assert min(am)>0
    amin=min(amin,min(am));amax=max(amax,max(am))
    for r in range(32):match[w[r]]+=p*aa[r]
    hubs=sum(1<<r for r in range(32) if w[r]==76)
    aval=lookup(aa)
    xval=lookup(x)
    sumalpha=sum(aa)
    # z_e = (sum_mixed c*x + sum_all q*alpha)/m, T-scaled.
    n=[[0]*16 for r in range(32)]
    first=[[0]*16 for r in range(32)]
    second=[[0]*16 for r in range(32)]
    third=[[0]*16 for r in range(32)]
    bottom=[[None]*16 for r in range(32)]
    top=[[None]*16 for r in range(32)]
    charges=[0]*32
    qsum=[0]*16
    for u,v in combinations(cols,2):
        hh=u&v
        k=hh.bit_count()
        mask=u^v
        assert mask.bit_count()==m[k]
        a1=aval(hh);a2=aval(mask)
        correction=Hc[k]*a1+Cc[k]*a2+Lc[k]*(sumalpha-a1-a2)
        qsum[k]+=m[k]*correction
        z=Cc[k]*xval(mask)+correction
        z2=z*z
        z3=z2*z
        nh=(mask&hubs).bit_count()
        for r in pos(mask):
            n[r][k]+=1
            first[r][k]+=z
            second[r][k]+=z2
            third[r][k]+=z3
            if bottom[r][k] is None or z<bottom[r][k]:bottom[r][k]=z
            if top[r][k] is None or z>top[r][k]:top[r][k]=z
            charges[r]+=nh
    for k in K:linear[k]-=p*qsum[k]
    for r in range(32):
        u=w[r]
        a0=am[r]
        assert sum(n[r])==u*(128-u)
        if u!=76:hubmass[u]+=p*charges[r]
        mean=0
        for k in K:
            size=n[r][k]
            if not size:continue
            Ncells+=size
            cc=C[k]
            coeff[k]+=p*a0*size
            h0=cc*x[r]
            firstmom=h0*size-first[r][k]
            secondmom=h0*h0*size-2*h0*first[r][k]+second[r][k]
            thirdmom=h0**3*size-3*h0**2*first[r][k]+3*h0*second[r][k]-third[r][k]
            assert secondmom>=0
            mean+=a0*(cc-B)*size+firstmom
            den=cc*a0
            assert -T<bottom[r][k]<=top[r][k]<T
            rawlo=h0-top[r][k]
            rawhi=h0-bottom[r][k]
            mindensity=min(mindensity,F(den+rawlo,T))
            maxdensity=max(maxdensity,F(den+rawhi,T))
            # Store max perturbation relative to a*c. Remainder bound is global.
            maxratio=max(maxratio,F(max(abs(rawlo),abs(rawhi)),den))
            assert den+rawlo>=l*S*a0+T//100 and den+rawhi<=h*S*a0-T//100
            quad=F(secondmom,2*T*den)
            cubic=F(-thirdmom,6*T*den**2)
            # h_d(d+x) = x^2/(2d) - x^3/(6d^2) + R, 0<=R<=quad*rho^2/(6(1-rho)).
            rho=up(F(max(abs(rawlo),abs(rawhi)),den))
            assert rho<F(1,10)
            lower-=up(-p*(quad+cubic))
            upper+=up(p*(quad+cubic+quad*rho**2/(6*(1-rho))))
        residual[u]+=p*mean
        den=T*Z[u]*a0/A
        ratio=F(mean)/den
        assert abs(ratio)<F(1,100)
        # N h_{a z}(a z + (mean/T)/N).
        quad=F(mean,2*T)*ratio
        cubic=-quad*ratio/3
        mglo-=up(-p*(quad+cubic))
        mghi+=up(p*(quad+cubic+quad*ratio**2/(6*(1-abs(ratio)))))
        dsq+=up(p*(abs(F(aa[r],A)*Z[u]/N+F(mean,T*N))+F(1,10**10))**2)
assert not any(match)
assert sum(residual)==0
assert [i for i,x in enumerate(hubmass) if not x]==[0,76,128]
tau=[-r/(t*T) if t else F(0) for r,t in zip(residual,hubmass)]
assert all(residual[u]+tau[u]*hubmass[u]*T==0 for u in range(129) if u!=76)
assert residual[76]==T*sum(x*y for x,y in zip(tau,hubmass))
eta=31*up(max(map(abs,tau)))
assert eta<F(1,10**10) and L>=l*F(amax,A) and H<=h*F(amin,A)
encoded=json.dumps(dict(shift=list(map(str,shift)),tau=list(map(str,tau))),separators=(',',':'))+'\n'
if len(sys.argv)>3:
    dest.write_text(encoded,encoding='ascii',newline='\n')
else:
    assert dest.read_text(encoding='ascii')==encoded, 'Inconsistent public transfer parameters'
digest(dest)
print('verified 128 tables, 1040384 pairs,',Ncells,'mixed cells, 129 probability and equal/mixed equations')
report('row scale range',F(amin,A),F(amax,A))
report('mixed density range',mindensity-eta,maxdensity+eta)
print('maximum |D/(ac)|',show(maxratio,16,True),'hub size at most',show(eta,18,True))
main=0
err=0
for k in K:
    u=(c[k]-b)/b
    assert abs(u)<F(1,20)
    log=sum((-1)**(r+1)*u**r/r for r in range(1,21))
    price=F(coeff[k],A)*c[k]+F(linear[k],T)
    main+=price*log-F(coeff[k],A)*(c[k]-b)
    err+=abs(price)*F(1,20)**21/(21*(1-F(1,20)))
# Both h derivatives <1 in absolute value along final transfer.
budget=2*up(sum(abs(t)*w for t,w in zip(tau,hubmass)))
print("scaled total transfer error budget",show(budget*F(10**6,32*N),20,True))
lo=main-err+lower-mghi-2*budget
hi=main+err+upper-mglo+2*budget
lnlo=sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(32))
lnhi=lnlo+F(9,4*3**65)
factor=F(10**6,32*N)
ell_min=l*F(amin,A)
assert 0<ell_min<=l
der=dsq*(1/ell_min+(h-l)/(2*ell_min**2))*10**6/(32*lnlo)
lo=lo*factor/lnhi
hi=hi*factor/lnlo
print('absolute derivative bound',show(der,16,True))
assert lo>der and F('9.9697217749343247')<=lo<=hi<=F('9.9697217775401566')
report('worst-prior excess microbits',lo,hi)
assert Ncells==15882300
