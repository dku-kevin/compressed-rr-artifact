"""Independent direct floating evaluation using literal 32x8128 density arrays.
Cross-check only. The rigorous upper bound is obtained with verify_scales.py."""
from pathlib import Path
import json,sys
import numpy as np
from fractions import Fraction as F
base=Path(__file__).resolve().parent
def load(i,name):return json.loads((Path(sys.argv[i]) if len(sys.argv)>i else base/name).read_bytes())
data=load(1,'cut.json')
pars=load(2,'scale-potentials.json')
extra=load(3,'scale-transfers.json')
tau=np.array([float(F(q)) for q in extra['tau']])
shift=np.array([float(F(q)) for q in extra['shift']])
res=np.zeros((2,129))
I,J=np.triu_indices(128,1)
H,L=21/19,11/13
def kl(x,b):return x*np.log1p((x-b)/b)-(x-b)
U=G=der=gap=0
for j,(p,cols) in enumerate(data):
    p=float(F(p))
    A=((np.array(cols,dtype=np.uint32)[None,:]>>np.arange(32)[:,None])&1).astype(np.uint8)
    w=A.sum(axis=1).astype(int)
    v=L+(H-L)*A
    z=v[:,I]*v[:,J]
    mixed=A[:,I]!=A[:,J]
    x=np.array(pars['x'][j])/pars['scale']
    a=1+np.array(pars['a'][j])/pars['scale']-shift[w]
    basepair=(32-(z*(~mixed)).sum(axis=0))/mixed.sum(axis=0)
    # Start from the target same and mixed densities and make every pair sum to 32.
    q=np.where(mixed,basepair,z)*a[:,None]+mixed*basepair*x[:,None]
    q+=mixed*((32-q.sum(axis=0))/mixed.sum(axis=0))
    hub=mixed&(w[:,None]==76)
    other=mixed*tau[w,None]
    q+=other*hub.sum(axis=0)-hub*other.sum(axis=0)
    assert (q>=a[:,None]*L**2-1e-13).all() and (q<=a[:,None]*H**2+1e-13).all()
    assert (v>=a[:,None]*L**2).all() and (v<=a[:,None]*H**2).all()
    gap=max(gap,np.max(abs(q.mean(axis=0)-1)))
    np.add.at(res[0],w,p*(a-1))
    np.add.at(res[1],w,p*((q-z)*mixed).mean(axis=1))
    U+=p*kl(q,z).mean()
    s=v.mean(axis=1)
    r=z.mean(axis=1)
    y=q.mean(axis=1)
    u=(y-r)/r
    G+=p*kl(y,r).mean()
    der+=p*((y-s)*np.log1p(u)-(r-s)*u).mean()
factor=1e6/np.log(2)
print('maximum pair normalization error',gap)
print('maximum weight residuals',np.max(abs(res),axis=1))
print('U=',U*factor,'G=',G*factor,'derivative G=',der*factor,'excess=',(U-G)*factor)
assert gap<1e-12 and np.max(abs(res))<1e-12 and U>der
assert 9.969721774<(U-G)*factor<9.969721778
