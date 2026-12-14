"""Check sequence privacy and the conditional message bound in Parts L and M."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json


def log_e(x):
    return Decimal(x.numerator).ln()-Decimal(x.denominator).ln()


def ratio(m,s):
    r=F(3**s,2**m)
    return (3+5*r)/(5+3*r)


def likelihood_sum(weights):
    # Each output of weight t overlaps a vector of weight w in at most min(t,w).
    return sum(comb(128,t)*max(F(3**min(w,t),2**(128+w)) for w in weights)
               for t in range(129))


def run():
    data=Path(__file__).resolve().parents[1]/"expected"/"permanent.json"
    exact=json.loads(data.read_bytes())["observations"]
    print("Reports, independent epsilon, memoized epsilon")
    for m in (1,2,4,8,16,32):
        r=[ratio(m,s) for s in range(m+1)]
        assert all(a<b for a,b in zip(r,r[1:]))
        eps=2*log_e(r[-1]/r[0])
        lo,hi=exact[str(m)]["historical_pure_epsilon"]
        assert lo<=eps*10**15<=hi
        print(m,f"{2*m*log_e(F(273,209)):.8f}",f"{eps:.8f}")
    print("Allowed weight range, log2 of likelihood sum, minimum integer width from this bound")
    for weights,b in (([40],24),([48],29),([56],33),(range(40,57),33),(range(129),42)):
        s=likelihood_sum(weights)
        if len(weights)==129:
            assert s==F(5,4)**128
        assert 2**(b-1)<s<=2**b
        print(min(weights),max(weights),f"{log_e(s)/Decimal(2).ln():.8f}",b)
    print("PASS")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    with localcontext() as ctx:
        ctx.prec=55
        run()
