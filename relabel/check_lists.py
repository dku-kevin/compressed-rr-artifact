"""Cross-check the central two selector results by reindexing the fixed-bank code."""
import json,sys
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'utility'))
from top_two import success

def read(p):return json.loads(p.read_bytes())
def main():
    if not __debug__:raise RuntimeError('enable assertions')
    d=ROOT/'data'
    coords=read(d/'domain_masks.json')
    rows=read(d/'hosts.json')['strict']['domains']
    target=read(HERE/'top2.json')
    buf=(d/'capped.bin').read_bytes()
    src=[int.from_bytes(buf[i:i+4],'little') for i in range(0,512,4)]
    for typ,file in [('xor32','coordinate_permutation.bin'),('cycle32','cycle_capped_32.bin')]:
        directory = d if typ == 'xor32' else HERE/'data'
        pi=list((directory/file).read_bytes())
        assert sorted(pi)==list(range(128))
        # Keep the external positions untouched and reorder the masks instead.
        total=Fraction()
        for r in range(32):
            order=[]
            for i in range(128):
                z=pi.index(i)
                new=(z^r) if typ=='xor32' else (z-z%32+(z+r)%32)
                order.append(src[pi[new]])
            total+=success(order,rows,coords,True)
        assert total/32==Fraction(target['banks']['capped'][typ]['top2'])
        print('PASS exact list probability using original scorer',typ, str(total/32))
if __name__=='__main__': main()
