"""Exact finite arithmetic used in the address and reverse-simulation lower bounds."""
from fractions import Fraction as F
from math import comb
import json


def verify():
    n = 128
    p = F(19,32)
    high,low = F(21,19),F(11,13)
    upper,lower = high**2,low**2
    mass = sum(comb(n,w)*p**w*(1-p)**(n-w)*(lower+(upper-lower)*F(w,n)) for w in range(2,n-1))
    threshold = n*(mass-1)/(upper-lower)
    four_address_antichain = comb(3,1)
    assert four_address_antichain < F(40995,10000) < threshold < F(40996,10000)
    difference = high-low
    def residual(w):
        return low**2+(2*low-1)*difference*F(w,n)+difference**2*F(w*(w-1),n*(n-1))-low
    candidates = [residual(w) for w in range(n+1)]
    assert all(x<y for x,y in zip(candidates,candidates[1:]))
    assert candidates[76:78] == [F(-4,31369),F(1551,815594)]
    return {"four_address_antichain":four_address_antichain,"strict_threshold":str(threshold),
            "full_view_residual_at_76":str(candidates[76]),"full_view_residual_at_77":str(candidates[77])}


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
