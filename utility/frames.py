"""Pack the 32 XOR layouts and absorb the first column shift into the address."""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import lcm
from pathlib import Path
import json
import os
import random
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'five_bit'))
from evaluate import A,B,H,L,M,KERNEL

HERE=Path(__file__).resolve().parent
MASK=(1<<M)-1
N=128


def encode_setup(index,shifts):
    packed=index
    for s in shifts[1:]:
        packed=(packed<<5)|((s-shifts[0])%M)
    return packed


def decode_setup(value,map_for_index):
    shifts=[0]*N
    for j in range(N-1,0,-1):
        shifts[j]=value&31
        value>>=5
    return map_for_index(value),shifts


@lru_cache(None)
def tickets(overlap):
    vals=[L,H] if overlap is None else [B,H*L+KERNEL[overlap],A]
    scale=lcm(*(w.denominator for w in vals))
    return [int(scale*w) for w in vals], M*scale


def address(bank,layout,shifts,active,rng):
    words=[]
    for i in active:
        j=layout[i]
        s=shifts[j]
        words.append(((bank[j]>>s)|(bank[j]<<(M-s)))&MASK)
    rates,total=tickets(None if len(words)==1 else (words[0]&words[1]).bit_count())
    r=rng.randrange(total)
    for a in range(M):
        r-=rates[sum((w>>a)&1 for w in words)]
        if r<0:
            return a
    raise AssertionError('invalid categorical probabilities')


def report(bank,layout,shifts,a):
    return sum(((bank[k]>>((shifts[k]+a)&31))&1)<<i for i,k in enumerate(layout))


def store(values,width):
    out=bytearray()
    accum=bits=0
    for v in values:
        assert 0<=v<1<<width
        accum=(accum<<width)|v
        bits+=width
        while bits>=8:
            bits-=8
            out.append((accum>>bits)&255)
        accum &= (1<<bits)-1
    if bits:
        out.append(accum<<(8-bits))
    return bytes(out)


def parse(raw,count,width):
    accum=bits=pos=0
    for _ in range(count):
        while bits<width:
            accum=(accum<<8)|raw[pos]
            pos+=1
            bits+=8
        bits-=width
        yield accum>>bits
        accum &= (1<<bits)-1
    assert pos==len(raw) and accum==0


def run(bankfile):
    stream=bankfile.read_bytes()
    assert len(stream)==4*N
    bank=[int.from_bytes(stream[i:i+4],'little') for i in range(0,len(stream),4)]
    ids=32
    permutation=list((HERE.parent/'data'/'coordinate_permutation.bin').read_bytes())
    assert sorted(permutation)==list(range(N))
    extra_table=store(permutation,7)
    permutation=list(parse(extra_table,N,7))
    inverse=[0]*N
    for i,y in enumerate(permutation):
        inverse[y]=i
    def map_for_index(index):
        return [permutation[x^index] for x in inverse]
    assert all(sorted(map_for_index(i))==list(range(N)) for i in range(ids))
    folder='packed_frames'
    width=(ids-1).bit_length()+5*(N-1)
    inputs=[(i,) for i in range(N)]+list(combinations(range(N),2))
    pub=random.Random(842759190)
    private=random.Random(123245677)
    downs,ups,original=[],[],sha256()
    for x in inputs:
        index=pub.randrange(ids)
        layout=map_for_index(index)
        shifts=[pub.randrange(M) for _ in range(N)]
        a=address(bank,layout,shifts,x,private)
        old=report(bank,layout,shifts,a)
        downs.append(encode_setup(index,shifts))
        ups.append((a+shifts[0])%M)
        original.update(old.to_bytes(N//8,'little'))
    dest=Path(os.environ['ARTIFACT_RESULTS'])/folder
    dest.mkdir(exist_ok=True)
    (dest/'layout.bin').write_bytes(extra_table)
    for name,values,w in [('setup',downs,width),('address',ups,5)]:
        (dest/(name+'.bin')).write_bytes(store(values,w))
    dial=(dest/'setup.bin').read_bytes()
    addr=(dest/'address.bin').read_bytes()
    recovered=sha256()
    count=len(inputs)
    for d,a in zip(parse(dial,count,width),parse(addr,count,5),strict=True):
        layout,shifts=decode_setup(d,map_for_index)
        recovered.update(report(bank,layout,shifts,a).to_bytes(N//8,'little'))
    assert original.digest()==recovered.digest()
    return dict(reports=count,down_bits=width,up_bits=5,packed_setup_bytes=len(dial),
                permutation_states=ids,static_layout_bytes=len(extra_table),
                packed_address_bytes=len(addr),direct_raw_bytes=count*N//8,
                decoded_sha256=recovered.hexdigest(),bank_sha256=sha256(stream).hexdigest(),
                setup_sha256=sha256(dial).hexdigest(),address_sha256=sha256(addr).hexdigest())



if __name__=="__main__":
    print(json.dumps(run(HERE.parent/"data/mean.bin"),indent=2))
