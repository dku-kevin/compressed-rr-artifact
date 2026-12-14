"""A second rational check of all proposed finite minima, using Bernstein coefficients."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from csv import DictReader
import json

here = Path(__file__).resolve().parent
N = comb(128, 2)
H, L = F(21,19), F(11,13)
h = (H+L)/126
K = F(26,25)
LN = F(693147180559946,10**15)
scale = 10**12
# Independent log check via log 2 = sum_{j>=1} (1/2)^j/j.
assert sum(F(1,j*2**j) for j in range(1,65))+F(1,65*2**64)<LN

def value(m,w,e,s):
    """Decompose the posterior mean into two same-bit blocks and a cut."""
    r = 128-w
    delta = F(m,127)
    yBy = F(w*r,128)*(1-delta)
    a11 = yBy+(h*(w-1)-1)*e
    a00 = yBy-(h*(r-1)-1)*e
    a01 = -a11-a00
    same = H*H*a11 + L*L*a00
    mu = same + H*L*a01
    assert mu <= N*L**2*(K-1-2*h)
    if min(w,r)<2:
        v = H**2*N*(1+2*delta/128+2*h)**2
    else:
        x = e + F(w*m,128)
        b2 = x*(m-x)/m + (delta**2-2*delta)*w*r/128**2
        cut = 4*b2 + 4*h*(1-delta)*e*(w-r)/128
        cut += h**2*max(w,r)*m*(1-delta)
        v = H*L*cut + same**2/(comb(w,2)*H**2+comb(r,2)*L**2)
    return s*mu - (3*s*s*v)/(6-2*s*K)

def check():
    results={}
    for m,j in [(8,210),(16,110),(32,50),(64,18)]:
        with (here/f"weights{m}.csv").open(encoding="ascii",newline="") as f:
            rows=list(DictReader(f))
        assert len(rows)==129
        total=F(0)
        for w,row in enumerate(rows):
            assert int(row["weight"])==w
            prob=F(comb(128,w)*19**w*13**(128-w),32**128)
            assert F(row["prob_Q"])==prob
            lo,hi,z,v=[F(row[name]) for name in ["lower_e","upper_e","minimizer_e","minimum"]]
            assert lo==max(0,m+w-128)-F(w*m,128)
            assert hi==min(w,m)-F(w*m,128)
            assert lo<=z<=hi
            def f(x):
                return value(m,w,x,F(j,1000))-v
            assert f(z)==0
            # On each side of the witness, certify nonnegativity of the
            # quadratic in the degree-two Bernstein basis on the interval.
            for end in (lo,hi):
                assert f(end)>=0 and 4*f((z+end)/2)-f(z)-f(end)>=0
            total+=prob*v
        scaled=total*scale/(LN*N)
        results[str(m)] = scaled.numerator//scaled.denominator
    assert results=={"8":37199380,"16":17619854,"32":6704349,"64":1424857}
    upper=json.loads((here.parent/"relabel/tight.json").read_bytes())["capped"]["cycle64"]["upper"]
    assert upper==15066300 and F(upper,results["32"])<F(22473,10000)
    return dict(floor_in_trillionths=results,selector_upper_in_trillionths=upper,weights_checked=516)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    print(json.dumps(check(),indent=2))
