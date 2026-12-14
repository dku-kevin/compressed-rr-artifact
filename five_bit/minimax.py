"""Enclose worst-prior excess for a fixed, unpermuted bank using sparse quadratic certificates."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from hashlib import sha256
import json
import sys
import numpy as np

from evaluate import A,B,H,L,M,P,KERNEL,SCALE,LN_HI,LN_LO,MASKS,log_interval,enclose


def prepare(bank):
    n=len(bank)
    edges=list(combinations(range(n),2))
    bits=[np.array([b>>i&1 for i in range(M)],dtype=bool) for b in bank]
    dx=(np.arange(M)[None,:]-np.arange(M)[:,None])%M
    records=[]
    per_k={}
    for k,delta in KERNEL.items():
        w=H*L+delta
        mass=2*(P-F(k,M))*w/M
        a,b=log_interval(w/(H*L))
        # Log can be negative; round the sum in natural units before division.
        per_k[k]=mass*a,mass*b
    memo={}
    for i,j in edges:
        overlap=[(bank[i]&((bank[j]>>t)|((bank[j]<<(M-t))&0xffffffff))).bit_count() for t in range(M)]
        hist=tuple(sorted(Counter(overlap).items()))
        if hist not in memo:
            lo=sum(mult*per_k[k][0] for k,mult in hist)
            hi=sum(mult*per_k[k][1] for k,mult in hist)
            assert lo>0
            # Round the simulator KL divergence outwards in units of 10^-19 bits.
            memo[hist]=enclose((lo/LN_HI,hi/LN_LO),10**19)
        w=np.array([int(KERNEL[k]*SCALE) for k in overlap],dtype=np.int64)
        kernel=w[dx]*(bits[i][:,None]!=bits[j][None,:])
        ri,rj=kernel.sum(axis=1).tolist(),kernel.sum(axis=0).tolist()
        squares=sum(2*(19-k)*int(x)**2 for k,x in zip(overlap,w,strict=True))
        d=M*squares-sum(v*v for v in ri+rj)
        assert d>=0 and sum(ri)==sum(rj)==0
        records.append((memo[hist],ri,rj,d))
    return edges,records


def search_prior(n,edges,records,curvature):
    mass=np.asarray([v[0][1]/10**19 for v in records])
    scale=M**3*SCALE**2
    row=np.asarray([(a,b) for _,a,b,_ in records],dtype=np.float64)/np.sqrt(float(scale))
    diag=np.asarray([float(d)/scale for _,_,_,d in records])
    side=np.asarray(edges)
    active=[int(mass.argmax())]
    weights=np.ones(1)
    def matvec(indices,coef):
        project=np.zeros((n,M))
        for k in (0,1):
            np.add.at(project,side[indices,k],coef[:,None]*row[indices,k])
        val=sum(np.einsum('ij,ij->i',row[:,k],project[side[:,k]]) for k in (0,1))
        val[indices]+=diag[indices]*coef
        return val
    for _ in range(500):
        ids=np.array(active)
        # Subspace optimum with sum one. Drop coordinates that would violate positivity.
        projected=np.zeros((len(ids),n,M))
        for k in (0,1):
            projected[np.arange(len(ids)),side[ids,k]]=row[ids,k]
        flat=projected.reshape(len(ids),-1)
        cov=flat@flat.T+np.diag(diag[ids])
        lhs=np.linalg.solve(2*curvature*cov,np.stack((mass[ids],np.ones(len(ids))),axis=1))
        multiplier=(lhs[:,0].sum()-1)/lhs[:,1].sum()
        optimum=lhs[:,0]-multiplier*lhs[:,1]
        bad=optimum<0
        if bad.any():
            step=min(weights[bad]/(weights[bad]-optimum[bad]))
            weights+=step*(optimum-weights)
            keep=weights>1e-12
            active=ids[keep].tolist()
            weights=weights[keep]
            weights/=weights.sum()
            continue
        weights=optimum
        gradient=mass-2*curvature*matvec(ids,weights)
        next_id=int(gradient.argmax())
        if gradient[next_id]-multiplier<1e-13:
            break
        assert next_id not in active
        active.append(next_id)
        weights=np.append(weights,0)
    else:
        raise ValueError('active set did not converge')
    ticket_count=10**9
    tickets=np.floor(weights*ticket_count).astype(np.int64)
    order=np.argsort(tickets-weights*ticket_count)
    tickets[order[:ticket_count-int(tickets.sum())]]+=1
    return {int(i):int(c) for i,c in zip(active,tickets,strict=True) if c}


def certificate(n,edges,records,tickets):
    scale=M**3*SCALE**2
    z=sum(tickets.values())
    sums=[[0]*M for _ in range(n)]
    for e,weight in tickets.items():
        row=records[e]
        for i,r in zip(edges[e],row[1:3],strict=True):
            for s,x in enumerate(r):
                sums[i][s]+=weight*x
    cov=[]
    for e,((i,j),(_,ri,rj,d)) in enumerate(zip(edges,records,strict=True)):
        num=(tickets.get(e,0)*d+sum(x*y for x,y in zip(sums[i],ri))
             +sum(x*y for x,y in zip(sums[j],rj)))
        cov.append(F(num,z*scale))
    variance=sum(F(w,z)*cov[e] for e,w in tickets.items())
    assert variance>0
    c_hi=1/(2*B*LN_LO)
    c_lo=1/(2*A*LN_HI)
    mass=sum(F(w*records[e][0][0],10**19*z) for e,w in tickets.items())
    low=mass-c_hi*variance
    # KL lower curvature entails a concave quadratic upper. Its tangent majorizes it.
    # Every singleton has U=0 and zero residual; include its zero gradient explicitly.
    upper=c_lo*variance+max(F(0),max(F(rec[0][1],10**19)-2*c_lo*k for k,rec in zip(cov,records)))
    assert upper>low
    return dict(rational_edge_tickets=[[*edges[e],w] for e,w in sorted(tickets.items())],
                marginal_variance=str(variance),bracket=enclose((low,upper)))


def run(file,n=128):
    raw=file.read_bytes()[:4*n]
    bank=[int.from_bytes(raw[i:i+4],'little') for i in range(0,4*n,4)]
    edges,records=prepare(bank)
    witnesses={}
    for label,bound in [('lower',B),('upper',A)]:
        tickets=search_prior(n,edges,records,1/(2*float(bound)*np.log(2)))
        witnesses[label]=certificate(n,edges,records,tickets)
    return dict(bank_sha256=sha256(raw).hexdigest(),bit_unit='1e-16, outward',
                model='supremum over all priors on singletons and doubletons, no coordinate relabel',
                worst_prior=[max(v['bracket'][0] for v in witnesses.values()),
                             min(v['bracket'][1] for v in witnesses.values())],
                witnesses=witnesses)


if __name__=='__main__':
    from pathlib import Path
    print(json.dumps(run(Path(sys.argv[1]) if len(sys.argv)>1 else MASKS),indent=2))
