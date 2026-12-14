"""Independent numerical check, not the rational proof. Requires NumPy 2.x.
Recompute all witnesses and dual objectives without importing the other scripts.
"""
import json, math, hashlib
from pathlib import Path
import numpy as np
root = Path(__file__).resolve().parent
data = root.parent/'data'
def path(name):
    return (root/'data' if name.startswith(('alternate_', 'cycle_')) else data)/name
cert = json.loads((root/'tight.json').read_text())
for fn,hs in cert['sha256'].items():
    assert hashlib.sha256(path(fn).read_bytes()).hexdigest()==hs
H,L=21/19,11/13
edges=np.triu_indices(128,1)
idx=np.zeros((128,128),dtype=np.int32)
idx[edges]=np.arange(len(edges[0]))
idx+=idx.T.copy()
rr,cc=edges
out={}
for name in ('baseline','mean','capped'):
    masks=np.unpackbits(np.frombuffer((data/(name+'.bin')).read_bytes(),np.uint8),bitorder='little').reshape(128,32)
    overlap=np.stack([(masks[rr]*np.roll(masks[cc],-d,axis=1)).sum(1) for d in range(32)],1).astype(float)
    assert overlap.min()>=6 and overlap.max()<=17 and np.all(overlap.sum(1)==361)
    c=(32-H*H*overlap-L*L*(overlap-6))/(2*(19-overlap))
    u=(2*(19-overlap)*c*np.log2(c/(H*L))).sum(1)/1024
    phase=(np.arange(32)[None,:]-np.arange(32)[:,None])%32
    arr=(c[:,phase]-H*L)*(masks[rr,:,None]!=masks[cc,None,:])
    left=arr.mean(2)
    right=arr.mean(1)
    r=arr-left[:,:,None]-right[:,None,:]
    d=np.einsum('ijk,ijk->i',r,r)/1024
    del r,arr
    for key,v in cert[name].items():
        xor=key.startswith('xor')
        op=key.rstrip('0123456789')
        m=int(key[len(op):])
        f='coordinate_permutation.bin' if xor else f'{op}_{name}_{m}.bin'
        pi=np.frombuffer(path(f).read_bytes(),np.uint8)
        inv=np.argsort(pi)
        edgeper=[]
        for t in range(m):
            pp=pi[inv^t if xor else inv//m*m+(inv+t)%m]
            edgeper.append(idx[pp[rr],pp[cc]])
        # Multiplicities allowed, so the smallest edge index identifies an orbit.
        edgeper=np.array(edgeper)
        _,oi,norm=np.unique(edgeper.min(0),return_inverse=True,return_counts=True)
        assert len(norm)==v['orbit_count']
        U=np.bincount(oi,u)/norm
        C=np.bincount(oi,d)/(norm**2*2*H**2*math.log(2))
        tau=v['threshold']*1e-12
        assert tau>=0
        dual=min(U.max(),tau+sum(np.maximum(0,U-tau)**2/(4*C)))
        w=np.zeros(len(rr))
        for x,y,k in v['witness_representative_and_weight_per_edge']:
            w[edgeper[:,idx[x,y]]]=k
        w/=w.sum()
        assert np.max(abs(w[edgeper]-w))<1e-14
        endpoint=np.zeros((128,32))
        np.add.at(endpoint,rr,w[:,None]*left)
        np.add.at(endpoint,cc,w[:,None]*right)
        var=(w*w)@d+np.sum(endpoint**2)/32
        lower=w@u-var/(2*L**2*math.log(2))
        a,b=v['lower']*1e-12,v['upper']*1e-12
        assert -1e-15 <= lower-a < 2e-12 and -1e-15 <= b-dual < 4e-12,(name,key,lower,a,dual,b)
        out[name+'_'+key]=[lower*1e6,dual*1e6]
print(json.dumps({'checked':len(out),'unit':'microbit, floating-point diagnostic only','witness_and_dual':out},indent=2))
