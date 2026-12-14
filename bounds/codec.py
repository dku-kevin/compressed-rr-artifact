"""Exact codec and deterministic frame checks for the scaled 128-table protocol.

Run python -IB bounds/codec.py from the repository root.

One report uses a fresh public word Codec.setup(), a private address
Codec.encode(word, marks), and the 128-tuple Codec.decode(word, address).
External positions and row addresses start at zero. Row 0 is the least
significant bit of each stored column mask. A permutation maps an external
coordinate to its stored column. The public word is a 7-bit table label
followed by a 717-bit lexicographic permutation rank. Stream each direction
separately, most significant bit first, with zero padding only at the end.
The number of reports in a packed block is agreed outside the payload.

SystemRandom supplies independent draws by default. The regression below
uses two seeded generators only for reproducibility. The fixed-state pass
reuses a word to test a probability table, not to prescribe state reuse.
"""
from argparse import ArgumentParser
from bisect import bisect_right
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate, combinations
from math import factorial, lcm
from pathlib import Path
from random import Random, SystemRandom
import json

N, M = 128, 32
LABEL, RANK, UP = 7, 717, 5
DOWN = LABEL + RANK
FACT = tuple(factorial(i) for i in range(N + 1))
H, L = F(21, 19), F(11, 13)
BASE = {k: (M - k*H**2 - (k-6)*L**2) / (2*(19-k)) for k in range(6, 16)}


HERE = Path(__file__).resolve().parent


def check_index(i, limit):
    if type(i) is not int or not 0 <= i < limit:
        raise ValueError("index outside its permitted range")


def unrank(rank):
    check_index(rank, FACT[N])
    left = list(range(N))
    order = []
    for size in reversed(FACT[:N]):
        digit, rank = divmod(rank, size)
        order.append(left.pop(digit))
    return tuple(order)


def rank_of(order):
    if len(order) != N:
        raise ValueError("wrong permutation length")
    left = list(range(N))
    rank = 0
    for col in order:
        check_index(col, N)
        rank = len(left)*rank + left.index(col)
        left.remove(col)
    return rank


def pack(words, width):
    """Return a bytes object, padding only the low end of its final byte."""
    if width <= 0:
        raise ValueError("nonpositive width")
    out = bytearray()
    pending = bits = 0
    for word in words:
        check_index(word, 1 << width)
        pending = (pending << width) | word
        bits += width
        whole, bits = divmod(bits, 8)
        out.extend((pending >> bits).to_bytes(whole, "big"))
        pending &= (1 << bits) - 1
    if bits:
        out.append(pending << (8-bits))
    return bytes(out)


def unpack(payload, width, count):
    """Check the supplied length and padding, then iterate over words."""
    if width <= 0 or count < 0 or len(payload) != (width*count+7)//8:
        raise ValueError("invalid packed length")
    pad = -width*count % 8
    if pad and payload[-1] & ((1 << pad)-1):
        raise ValueError("nonzero padding")
    pending = bits = start = 0
    for _ in range(count):
        size = (width-bits+7)//8
        pending = (pending << (8*size)) | int.from_bytes(payload[start:start+size], "big")
        start += size
        bits += 8*size-width
        yield pending >> bits
        pending &= (1 << bits)-1


def integers(values):
    denom = lcm(*(v.denominator for v in values))
    return denom, tuple(v.numerator*(denom//v.denominator) for v in values)


class Table:
    """Exact row densities use a common integer denominator for each table."""

    def __init__(self,masks,scales,potentials,tau):
        self.masks=tuple(masks)
        self.weights=tuple(sum((v>>i)&1 for v in masks) for i in range(M))
        self.hubs=sum(1<<i for i,w in enumerate(self.weights) if w==76)
        self.a,self.x=scales,potentials
        # Every mixed row needs c_k*(a_i+x_i) before normalization.
        sums=[a+x for a,x in zip(self.a,self.x)]
        values=[H,L,*[a*H**2 for a in self.a],*[a*L**2 for a in self.a],
                *[tau[w] for w in self.weights],*[BASE[k]*v for k in range(6,16) for v in sums]]
        denom,nums=integers(values)
        # This factor also clears the mixed-row averaging denominators.
        factor=lcm(*(38-2*k for k in range(6,16)))
        self.scale=factor*denom
        nums=tuple(factor*v for v in nums)
        self.high1,self.low1=nums[:2]
        self.high,self.low,self.shift=[nums[2+i*M:2+(i+1)*M] for i in range(3)]
        self.base={k:nums[2+(k-3)*M:2+(k-2)*M] for k in range(6,16)}

    def law(self,order,marks):
        if not 1<=len(marks)<=2 or len(set(marks))!=len(marks):
            raise ValueError("one or two distinct positions required")
        for j in marks:
            check_index(j,N)
        x=self.masks[order[marks[0]]]
        if len(marks)==1:
            return tuple(self.high1 if (x>>i)&1 else self.low1 for i in range(M))
        y=self.masks[order[marks[1]]]
        mix=x^y
        k=(x&y).bit_count()
        rows=[i for i in range(M) if (mix>>i)&1]
        assert len(rows)==38-2*k
        out=[self.high[i] if (x>>i)&1 else self.low[i] for i in range(M)]
        for i in rows:
            out[i]=self.base[k][i]
        correction,rem=divmod(M*self.scale-sum(out),len(rows))
        assert not rem
        hub_count=(mix&self.hubs).bit_count()
        back=sum(self.shift[i] for i in rows if self.weights[i]!=76)
        for i in rows:
            out[i]+=correction+(-back if self.weights[i]==76 else hub_count*self.shift[i])
        return tuple(out)

    def valid(self,counts):
        return sum(counts)==M*self.scale and all(l<=v<=u for l,v,u in zip(self.low,counts,self.high,strict=True))


class Codec:
    def __init__(self,data):
        if not __debug__: raise RuntimeError("Keep assertions enabled")
        pot=json.loads((HERE/'scale-potentials.json').read_bytes())
        trans=json.loads((HERE/'scale-transfers.json').read_bytes())
        shift=list(map(F,trans['shift']))
        self.tau=list(map(F,trans['tau']))
        assert len(data)==1<<LABEL and (FACT[N]-1).bit_length()==RANK
        self.prob=tuple(F(t[0]) for t in data)
        self.total,masses=integers(self.prob)
        self.cdf=tuple(accumulate(masses))
        assert min(masses)>0 and self.cdf[-1]==self.total
        self.tables=[]
        for (_,cols),a,x in zip(data,pot['a'],pot['x'],strict=True):
            weights=[sum((c>>i)&1 for c in cols) for i in range(M)]
            scales=[1+F(v,pot['scale'])-shift[w] for v,w in zip(a,weights,strict=True)]
            self.tables.append(Table(cols,scales,[F(v,pot['scale']) for v in x],self.tau))

    def setup(self, rng=None):
        if rng is None:
            rng = SystemRandom()
        label = bisect_right(self.cdf, rng.randrange(self.total))
        return (label << RANK) | rng.randrange(FACT[N])

    def state(self, word):
        check_index(word, 1 << DOWN)
        label, rank = divmod(word, 1 << RANK)
        return self.tables[label], unrank(rank)

    def encode(self,word,marks,rng=None):
        if rng is None:
            rng=SystemRandom()
        table,order=self.state(word)
        counts=table.law(order,tuple(marks))
        if not table.valid(counts):
            raise ValueError("invalid address distribution")
        return bisect_right(tuple(accumulate(counts)),rng.randrange(M*table.scale))

    def decode(self, word, address):
        check_index(address, M)
        table, order = self.state(word)
        return tuple((table.masks[col] >> address) & 1 for col in order)


def reference(table, order, marks, tau):
    """Slow Fraction check with individual equal-and-opposite transfers."""
    cols = [table.masks[order[j]] for j in marks]
    hits = [sum((x >> i) & 1 for x in cols) for i in range(M)]
    if len(cols) == 1:
        return [H if b else L for b in hits]
    mid = H*L
    k = hits.count(2)
    mixed = [i for i,b in enumerate(hits) if b == 1]
    base = mid - (H-L)**2 * (k-F(361,32)) / len(mixed)
    law = [[L**2, base, H**2][b] for b in hits]
    offset=(sum(q*(a-1) for q,a in zip(law,table.a))+base*sum(table.x[i] for i in mixed))/len(mixed)
    law=[q*a for q,a in zip(law,table.a)]
    for i in mixed:
        law[i]+=base*table.x[i]-offset
        if table.weights[i] != 76:
            for j in mixed:
                if table.weights[j] == 76:
                    law[i] += tau[table.weights[i]]
                    law[j] -= tau[table.weights[i]]
    return law


def expect_rejection(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("invalid message accepted")


def test(path):
    raw = path.read_bytes()
    codec = Codec(json.loads(raw))
    public_seed, private_seed = 20261212, 20261213
    public, private = Random(public_seed), Random(private_seed)
    assert unrank(0) == tuple(range(N))
    assert unrank(FACT[N]-1) == tuple(reversed(range(N)))
    assert unrank(FACT[N-1]) == (1,0,*range(2,N))
    # Hit both ends of every label interval, even exceptionally rare ones.
    left = 0
    for label, (prob, right) in enumerate(zip(codec.prob, codec.cdf)):
        assert F(right-left,codec.total) == prob
        assert bisect_right(codec.cdf, left) == bisect_right(codec.cdf,right-1) == label
        left = right
    edge_words = [(i << RANK) | j for i in range(1 << LABEL)
                  for j in (0, FACT[N]-1, public.randrange(FACT[N]))]
    assert list(unpack(pack(edge_words,DOWN),DOWN,len(edge_words))) == edge_words
    vectors = rational_checks = 0
    for word in edge_words:
        label, rank = divmod(word,1 << RANK)
        table, order = codec.state(word)
        assert rank_of(order) == rank and table is codec.tables[label]
        # Independently take the stored row, then scatter it by the inverse.
        inv = [0]*N
        for j,col in enumerate(order):
            inv[col] = j
        for row in range(M):
            want = [0]*N
            for col, mask in enumerate(table.masks):
                want[inv[col]] = (mask >> row) & 1
            assert codec.decode(word,row) == tuple(want)
            vectors += 1
        for marks in ((0,), (0,1), (1,127)):
            nums = table.law(order,marks)
            assert sum(nums) == M*table.scale
            assert table.valid(nums)
            assert [F(x,table.scale) for x in nums] == reference(table,order,marks,codec.tau)
            rational_checks += 1

    # Independently verify the bit order and every alignment modulo eight.
    for width in (DOWN,UP):
        for size in range(17):
            words = [public.getrandbits(width) for _ in range(size)]
            blob = pack(words,width)
            assert list(unpack(blob,width,size)) == words
            expected = "".join(f"{x:0{width}b}" for x in words)
            assert "".join(f"{x:08b}" for x in blob) == expected+"0"*(-len(expected)%8)
    expect_rejection(lambda: codec.state(FACT[N]))
    expect_rejection(lambda: codec.state(1 << DOWN))
    expect_rejection(lambda: codec.decode(0,32))
    expect_rejection(lambda: codec.encode(0,(1,1)))
    expect_rejection(lambda: codec.encode(0,(128,)))
    expect_rejection(lambda: list(unpack(b"\x01",UP,1)))
    expect_rejection(lambda: list(unpack(b"",DOWN,1)))
    expect_rejection(lambda: list(unpack(b"\x00"*92,DOWN,1)))

    inputs = [(i,) for i in range(N)] + list(combinations(range(N),2))
    count = len(inputs)
    runs = []
    for fresh in (False,True):
        words = ([codec.setup(public) for _ in inputs] if fresh
                 else [codec.setup(public)]*count)
        downstream = pack(words,DOWN)
        received = list(unpack(downstream,DOWN,count))
        assert received == words
        # encode() checks the exact total and both density bounds on every call.
        addresses = [codec.encode(word,x,private) for word,x in zip(received,inputs)]
        upstream = pack(addresses,UP)
        replies = list(unpack(upstream,UP,count))
        assert replies == addresses
        for word, row in zip(words,replies):
            bits = codec.decode(word,row)
            table,order = codec.state(word)
            assert len(bits)==N and sum(bits)==table.weights[row]
            assert all(bits[j] == (table.masks[col] >> row & 1) for j,col in enumerate(order))
        runs.append(dict(setup="fresh per input" if fresh else "fixed regression fixture",
                         singleton_inputs=N,pair_inputs=count-N,exact_normalizations=count,
                         two_way_roundtrips=count,distinct_labels=len({x >> RANK for x in words}),
                         distinct_addresses=len(set(addresses)),
                         downstream_bytes=len(downstream),upstream_bytes=len(upstream),
                         downstream_sha256=sha256(downstream).hexdigest(),
                         upstream_sha256=sha256(upstream).hexdigest()))
    assert raw == path.read_bytes()
    return dict(result="PASS",protocol="scaled mixture",
                potentials_sha256=sha256((HERE/"scale-potentials.json").read_bytes()).hexdigest(),
                transfers_sha256=sha256((HERE/"scale-transfers.json").read_bytes()).hexdigest(),
                witness_sha256=sha256(raw).hexdigest(),
                public_seed=public_seed,private_seed=private_seed,
                bits=dict(table=LABEL,permutation=RANK,down=DOWN,up=UP),
                padded_bytes_for_one_report=dict(down=(DOWN+7)//8,up=(UP+7)//8),
                label_intervals_checked=len(codec.cdf),permutation_roundtrips=len(edge_words),
                all_address_decodes=vectors,independent_fraction_laws=rational_checks,
                pack_alignment_cases=34,invalid_cases_rejected=8,runs=runs,
                scope="Deterministic finite checks. No exhaustive permutation or distribution test.")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path",type=Path,nargs="?",default=Path(__file__).with_name("cut.json"))
    print(json.dumps(test(parser.parse_args().path),indent=2))
