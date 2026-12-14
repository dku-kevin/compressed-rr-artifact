"""Verify setup and reply packing using the same XOR control seeds as frames.py."""
from audit import DATA, N, M, H, L, EDGES, correction, layouts
from hashlib import sha256
from math import lcm
import json
from functools import cache
import random
def pack(seq,width):
    buf=bytearray()
    acc=n=0
    for x in seq:
        assert 0<=x<1<<width
        acc=(acc<<width)+x
        n+=width
        while n>=8:
            n-=8
            buf.append(acc>>n)
            acc&=(1<<n)-1
    assert n==0
    return bytes(buf)
def unpack(buf,width):
    n=acc=0
    for v in buf:
        acc=(acc<<8)+v
        n+=8
        while n>=width:
            n-=width
            yield acc>>n
            acc&=(1<<n)-1
    assert n==0
def layout(pi,m,op):
    assert len(pi)==N and sorted(pi)==list(range(N))
    inv=[pi.index(i) for i in range(N)]
    return [[pi[(x^i) if op=='xor' else x//m*m+(x+i)%m] for x in inv] for i in range(m)]
@cache
def tickets(k):
    prob = [L,H] if k is None else [L**2,H*L+correction[k],H**2]
    scale=lcm(*(v.denominator for v in prob))
    return [int(v*scale) for v in prob],scale*M
def run(name, m, op, path):
    static=pack(list(path.read_bytes()),7)
    assert len(static)==112
    maps=layout(list(unpack(static,7)),m,op)
    bank=(DATA/(name+'.bin')).read_bytes()
    words = [int.from_bytes(bank[j:j+4],'little') for j in range(0,len(bank),4)]
    rot = [[((w>>i)|(w<<(32-i)))&0xffffffff for i in range(32)] for w in words]
    pub=random.Random(842759190)
    priv=random.Random(123245677)
    downs,ups,ref=[],[],[]
    def decode(p,s,a):
        return sum(((words[j]>>((s[j]+a)%32))&1)<<i for i,j in enumerate(p))
    for active in [(i,) for i in range(128)]+EDGES:
        idx=pub.randrange(m)
        s=[pub.randrange(32) for _ in range(N)]
        p=maps[idx]
        col=[rot[p[i]][s[p[i]]] for i in active]
        k=None if len(col)==1 else (col[0]&col[1]).bit_count()
        units,total=tickets(k)
        r=priv.randrange(total)
        price=[units[sum((c>>j)&1 for c in col)] for j in range(M)]
        assert sum(price)==total
        for a,w in enumerate(price):
            r-=w
            if r<0:break
        ref.append(decode(p,s,a))
        d=idx
        for v in s[1:]:d=d*32+(v-s[0])%32
        downs.append(d)
        ups.append((a+s[0])%32)
    width=635+(m-1).bit_length()
    down=pack(downs,width)
    up=pack(ups,5)
    out=sha256()
    for d,a,y in zip(unpack(down,width),unpack(up,5),ref,strict=True):
        ss=[0]+[(d>>(5*(127-i)))&31 for i in range(1,128)]
        z=decode(maps[d>>635],ss,a)
        assert z==y
        out.update(z.to_bytes(16,'little'))
    assert len(ref)==8256
    if op=='xor' and name=='mean':
        assert out.hexdigest()=='7727fa60196451e46f04a8865196a8e823f5f440ddd53c3a23f9d5172e362d02'
        assert sha256(down).hexdigest()=='4e01058037da524c26437f09b901ed354235bd06eab8f8b3871c19273ff98317'
        assert sha256(up).hexdigest()=='ab688744564293674b1fb836a7c7bd00f725df24eead56bc09b92e13a10d5437'
    return dict(verified=len(ref),down_bits=width,up_bits=5,down_bytes=len(down),up_bytes=len(up),
                table_bytes=len(bank),layout_bytes=len(static),decoded_sha256=out.hexdigest(),
                down_sha256=sha256(down).hexdigest(),up_sha256=sha256(up).hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    results = {
        f"{name}_{op}{m}": run(name, m, op, path)
        for name in ("baseline", "mean", "capped")
        for op, m, path in layouts(name)
        if op != "xor" or m == 32
    }
    print(json.dumps(results, indent=2, sort_keys=True))
