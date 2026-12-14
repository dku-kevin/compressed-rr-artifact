"""Rational enclosure of receiver excess information for a fixed cyclic mask bank."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import comb, lcm
from pathlib import Path
import json

import numpy as np

MASKS = Path(__file__).resolve().parents[1]/'data'/'baseline.bin'


def log_interval(x, terms=40):
    """Enclose the natural logarithm by bounding the tail of the atanh series."""
    assert x>0
    z = (x-1)/(x+1)
    center = 2*sum(z**(2*j+1)/(2*j+1) for j in range(terms))
    error = 2*abs(z)**(2*terms+1)/((2*terms+1)*(1-z*z))
    return center-error, center+error


M=32
P,Q=F(19,32),F(21,32)
H,L=Q/P,(1-Q)/(1-P)
A,B=H*H,L*L
LN_LO,LN_HI=log_interval(F(2))
KERNEL={k:-(H-L)**2*(F(k,M)-P**2)/(2*(P-F(k,M))) for k in range(6,18)}
SCALE=lcm(*(v.denominator for v in KERNEL.values()))


def enclose(pair,scale=10**16):
    l,u=pair
    assert l<=u
    return [l.numerator*scale//l.denominator,-((-u.numerator*scale)//u.denominator)]


def marginal_variance(masks):
    n=len(masks)
    shifts=np.arange(M)
    diff=(shifts[None,:]-shifts[:,None]) % M
    bitsets=[np.array([(mask>>i)&1 for i in range(M)],dtype=bool) for mask in masks]
    # Each row sum is for a fixed cyclic position of one endpoint.
    vertex_sums=[[0]*M for _ in masks]
    square_terms=0
    row_squares=0
    counts=Counter()
    for i,j in combinations(range(n),2):
        b=masks[j]
        overlap=[(masks[i]&((b>>s)|(b<<(M-s))&0xffffffff)).bit_count() for s in range(M)]
        assert min(overlap)>=6 and max(overlap)<=17 and sum(overlap)==19**2
        counts.update(overlap)
        # y_j(t) at t=s_i+d; at given d, sum_i y_i(i)y_j(i+d)=K(d).
        weight=np.array([int(KERNEL[k]*SCALE) for k in overlap],dtype=np.int64)
        kernel=weight[diff]*(bitsets[i][:,None]!=bitsets[j][None,:])
        left=kernel.sum(axis=1).tolist()
        right=kernel.sum(axis=0).tolist()
        assert sum(left)==sum(right)==0
        # At a fixed relative shift exactly 2(19-K) positions are mixed.
        square_terms+=sum(2*(19-k)*int(w)**2 for k,w in zip(overlap,weight,strict=True))
        for endpoint,projection in ((i,left),(j,right)):
            row_squares+=sum(v*v for v in projection)
            vertex_sums[endpoint]=[a+b for a,b in zip(vertex_sums[endpoint],projection,strict=True)]
    first_order=sum(v*v for row in vertex_sums for v in row)
    diagonal=F(square_terms,M**2*SCALE**2)
    degenerate=diagonal-F(row_squares,M**3*SCALE**2)
    variance=degenerate+F(first_order,M**3*SCALE**2)
    assert variance>=0 and degenerate>=0
    return variance,counts


def simulator(hist,n):
    # KL to a specific reverse kernel, averaged uniformly over doubletons.
    lo=hi=F(0)
    for k,num in hist.items():
        u=F(k,M)
        c=H*L+KERNEL[k]
        a,b=log_interval(c/(H*L))
        mass=F(num,comb(n,2)*M)*2*(P-u)*c
        lo+=mass*a
        hi+=mass*b
    return lo/LN_HI,hi/LN_LO


def group_analysis(n,unnormalized,upper,pair_mass):
    variance=unnormalized*(pair_mass/comb(n,2))**2
    correction=variance/(2*A*LN_HI),variance/(2*B*LN_LO)
    actual=upper[0]*pair_mass-correction[1],upper[1]*pair_mass-correction[0]
    return dict(simulator=enclose((upper[0]*pair_mass,upper[1]*pair_mass)),
                marginal_correction=enclose(correction),extra_information=enclose(actual),
                marginal_variance=str(variance))


def evaluate(file,n):
    raw=file.read_bytes()[:4*n]
    assert len(raw)==4*n
    masks=[int.from_bytes(raw[i:i+4],'little') for i in range(0,len(raw),4)]
    assert all(mask.bit_count()==19 for mask in masks)
    variance,hist=marginal_variance(masks)
    upper=simulator(hist,n)
    worst=group_analysis(n,variance,upper,F(1))
    uniform=group_analysis(n,variance,upper,F(n-1,n+1))
    error=F(worst['marginal_variance'])*(1/B+(A-B)/(2*B**2))/LN_LO
    assert upper[0]>error
    return dict(bank_sha256=sha256(raw).hexdigest(),n=n,address_count=M,
                unit='1e-16 bits per report; endpoints rounded outwards',
                intersection_hist=dict(sorted(hist.items())),
                uniform_over_singles_and_pairs=uniform, uniform_over_pairs=worst,
                worst_prior_after_public_two_transitive_relabeling='uniform over all pairs',
                upper_absolute_marginal_derivative=enclose((error,error))[1])


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('file',nargs='?',type=Path,default=MASKS)
    parser.add_argument('--n',type=int,default=128)
    args=parser.parse_args()
    print(json.dumps(evaluate(args.file,args.n),indent=2))
