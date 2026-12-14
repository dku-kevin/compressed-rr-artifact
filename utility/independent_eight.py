"""Independent m=8 check using exact top-two tail integration and different Monte Carlo."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb,lcm,prod
from pathlib import Path
import hashlib
import json
import numpy as np

HERE=Path(__file__).resolve().parent
PUBLIC=HERE.parent/'data'
M=8
N=128
COUNTS=json.loads((PUBLIC/'hosts.json').read_text())['strict']['domains']
HASHED=json.loads((PUBLIC/'domain_masks.json').read_text())
PRIOR=[F(r['count'],sum(q['count'] for q in COUNTS)) for r in COUNTS]
assert len(PRIOR)==10 and sum(PRIOR)==1
COHORTS=[[tuple(HASHED[r['domain']][c]) for r in COUNTS] for c in range(32)]


def components(edges):
    adj=defaultdict(set)
    for e in edges:
        for v in e:
            adj[v].update(e)
    seen=set()
    groups=[]
    for v in adj:
        if v in seen:
            continue
        pending=[v]; group=set()
        while pending:
            u=pending.pop()
            if u not in group:
                group.add(u); pending.extend(adj[u]-group)
        seen.update(group); groups.append(sorted(group))
    return groups


def exact_model(edges,pmf,ratio):
    # Index distinct score thresholds. Keep probability masses in integer units.
    values={F(0)}
    for prior,e in zip(PRIOR,edges):
        if len(e)==1: values.update(prior*x for x in ratio)
        else: values.update(prior*x*y for x in ratio for y in ratio)
    scores=sorted(values)
    index={x:i for i,x in enumerate(scores)}
    den_score=lcm(*(x.denominator for x in scores))
    den_mass=lcm(*(x.denominator for x in pmf))
    coords=np.array([int(x*den_mass) for x in pmf],dtype=object)
    groups=[]
    for g in components(edges):
        size=len(g)
        ix=np.indices((len(pmf),)*size).reshape(size,-1)
        mass=coords[ix].prod(axis=0)
        score=[]
        for prior,e in zip(PRIOR,edges):
            if e[0] not in g: continue
            x=ix[g.index(e[0])]
            if len(e)==1:
                table=np.array([index[prior*z] for z in ratio])
                score.append(table[x])
            else:
                y=ix[g.index(e[1])]
                table=np.array([[index[prior*z*w] for w in ratio] for z in ratio])
                score.append(table[x,y])
        score=np.sort(np.asarray(score),axis=0)
        if len(score)==1:
            two=np.zeros_like(score[0])
        else:
            two=score[-2]
        # CDF evaluated just below the threshold, so ties have no special assumptions.
        def below(row):
            hist=[0]*len(scores)
            for j,v in zip(row.tolist(),mass.tolist()):
                hist[j]+=v
            cumul=[0]
            for x in hist[:-1]: cumul.append(cumul[-1]+x)
            return cumul
        groups.append((below(score[-1]),below(two),den_mass**size))
    prior_threshold=0; total=0; norm=prod(g[-1] for g in groups)
    for ix,value in enumerate(scores[1:],1):
        p0,p1=1,0
        for first,second,_ in groups:
            a=first[ix]; b=second[ix]-a
            p0,p1=p0*a,p1*a+p0*b
        threshold=int(value*den_score)
        total+=(threshold-prior_threshold)*(2*norm-2*p0-p1)
        prior_threshold=threshold
    return F(total,den_score*norm)


def grid(i,k,bits):
    # Use direct dot product at the 32 common address extensions.
    p=19/32; H=21/19; L=11/13
    pos=np.arange(32)
    shifted=(pos[:,None]+pos[None,:])%32
    l=bits[i][shifted].astype(np.int32)
    if k is None:
        levels=np.where(l[:,0],H,L)[:,None]*np.ones((1,32))
        return levels,levels
    r=bits[k][shifted].astype(np.int32)
    u=l@r.T/32
    raw=np.where(l[:,0,None],H,L)*np.where(r[None,:,0],H,L)
    mix=(1-u*H**2-(1-2*p+u)*L**2)/(2*(p-u))
    out=np.where(l[:,0,None]==r[None,:,0],raw,mix)
    for a in (0,1):
        for b in (0,1):
            select=(l[:,0,None]==a)&(r[None,:,0]==b)
            assert abs(out[select].mean()-raw[select].mean())<3e-15
    assert abs(out.mean()-1)<2e-15
    return raw,out


def fresh_mc(edges,bank,rep_cohort):
    used=sorted(set(v for e in edges for v in e))
    prep=[]
    for e in edges:
        j=e[0]; k=e[1] if len(e)==2 else None
        raw,richer=grid(j,k,bank)
        prep.append((used.index(j),used.index(k) if k is not None else used.index(j),raw,richer))
    reps,paths=16,2048
    gains=[]
    for b in range(reps):
        rng=np.random.default_rng(np.random.SeedSequence([816883071,rep_cohort,b]))
        s=rng.integers(0,32,size=(len(used),paths,M),dtype=np.uint8)
        plain=np.empty((len(PRIOR),paths));rich=np.empty_like(plain)
        for i,(left,right,ra,ri) in enumerate(prep):
            plain[i]=float(PRIOR[i])*ra[s[left],s[right]].prod(axis=1)
            rich[i]=float(PRIOR[i])*ri[s[left],s[right]].prod(axis=1)
        ix=np.argsort(plain,axis=0)[-2:]
        richer_action=np.partition(rich,-2,axis=0)[-2:].sum(axis=0)
        native_action=np.take_along_axis(rich,ix,axis=0).sum(axis=0)
        gain=richer_action-native_action
        assert np.min(gain)>-1e-15
        gains.append(gain.mean())
    return np.asarray(gains)


def main():
    raw=(PUBLIC/'capped.bin').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='2149723463c5b7311b78e2a74f5d760860c27a1769c1582ae9788c433b789691'
    bits=np.unpackbits(np.frombuffer(raw,dtype=np.uint8),bitorder='little').reshape(N,32)
    assert (bits.sum(axis=1)==19).all()
    f0=[F(comb(M,j),2**M) for j in range(M+1)]
    f1=[F(comb(M,j)*3**j,4**M) for j in range(M+1)]
    q=[(5*u+3*v)/8 for u,v in zip(f0,f1)]
    rr=[(3*u+5*v)/(5*u+3*v) for u,v in zip(f0,f1)]
    assert sum(q)==sum(x*y for x,y in zip(q,rr))==1
    memo=perm=F(0); gains=[]
    for c,edges in enumerate(COHORTS):
        memo+=exact_model(edges,q,rr)/32
        perm+=exact_model(edges,[F(5,8),F(3,8)],[F(3,5),F(5,3)])/32
        gains.append(fresh_mc(edges,bits,c))
    pg=100*(perm-memo)
    reps=np.mean(gains,axis=0)*100
    avg=float(reps.mean())
    err=2.13145*float(reps.std(ddof=1))/4
    result=dict(m=M,domains=len(PRIOR),memo_native_percent=float(100*memo),
                permanent_percent=float(100*perm),permanent_gain_pp=float(pg),
                permanent_gain_fraction=str(pg),
                permanent_gain_fraction_sha256=hashlib.sha256(str(pg).encode()).hexdigest(),
                fresh_gain_pp=avg,fresh_95_mc=[avg-err,avg+err],fresh_reps_pp=reps.tolist(),
                fresh_paths_per_cohort_per_rep=2048)
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
