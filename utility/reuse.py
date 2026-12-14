"""Exact repeated-output collision probabilities and a deterministic wire roundtrip."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb, lcm
from pathlib import Path
from random import Random
import json


HERE = Path(__file__).resolve().parent
N, M = 128, 32
P, Q = F(19, 32), F(21, 32)
H, L = Q / P, (1 - Q) / (1 - P)
PERMANENT = F(3, 8), F(5, 8)
INSTANT = F(1, 2), F(3, 4)


def decimal(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def display(x):
    return format(decimal(x), '.21g')


def equality_pair(probability):
    return probability**2 + (1-probability)**2


def collision(k):
    iid_terms = (equality_pair(P), equality_pair(Q))
    memo_terms = tuple((1 - u) * equality_pair(INSTANT[0]) + u * equality_pair(INSTANT[1])
                       for u in PERMANENT)
    exact_terms = []
    for u in PERMANENT:
        atoms = Counter()
        for b, y1, y2 in product((0, 1), repeat=3):
            base = INSTANT[b]
            atoms[y1, y2] += (u if b else 1-u) * (base if y1 else 1-base) * (base if y2 else 1-base)
        assert sum(atoms.values()) == 1
        exact_terms.append(atoms[0, 0] + atoms[1, 1])
    assert tuple(exact_terms) == memo_terms == (F(35, 64), F(37, 64))
    iid, memo = (a**(N-k) * b**k for a, b in (iid_terms, memo_terms))
    return dict(active=k, iid=display(iid), memoized=display(memo), iid_exact=str(iid), memoized_exact=str(memo),
                no_adaptation_tv_lower_correction_to_1_over_32=display(memo),
                reports33_any_duplicate_native_union_bound=display(comb(M+1, 2)*memo),
                fresh_layouts_collision_floors={str(g):str(F(1, M*g)) for g in (1, 32, 64, 16256)})


def entropy(probs):
    logarithm_2 = Decimal(2).ln()
    return -sum(decimal(p) * decimal(p).ln() / logarithm_2 for p in probs if p)


def native_entropy(k, m):
    counts_n = N-k, k
    iid = sum(n * entropy((p, 1-p)) for n, p in zip(counts_n, (P, Q), strict=True))
    memo = counts = Decimal(0)
    for u, n in zip(PERMANENT, counts_n, strict=True):
        masses = [(1 - u) * F(1, 2)**m + u * F(3, 4)**w * F(1, 4)**(m-w) for w in range(m+1)]
        count_mass = [comb(m, w) * prob for w, prob in enumerate(masses)]
        assert sum(count_mass) == 1
        counts += n * entropy(count_mass)
        memo -= n * sum(decimal(weight) * decimal(prob).ln() / Decimal(2).ln()
                        for weight, prob in zip(count_mass, masses, strict=True))
    assert memo >= counts
    return dict(active=k, rounds=m, iid=str(m*iid), memoized=str(memo), memoized_counts=str(counts),
                iid_needed_setup_with_fixed_decoder=str(m*iid-5*m),
                memoized_needed_setup_with_fixed_decoder=str(memo-5*m),
                memoized_needed_setup_with_strong_equivalence_and_private_decoder=str(counts-5*m))


def pack(values, width):
    value = 0
    for part in values:
        assert 0 <= part < 1 << width
        value = (value << width) | part
    return value.to_bytes((len(values) * width + 7) // 8, 'big')


def unpack(payload, count, width):
    v = int.from_bytes(payload, 'big')
    assert v >> (count * width) == 0
    return [(v >> (i * width)) & ((1 << width) - 1) for i in reversed(range(count))]


def roundtrip():
    raw = (HERE.parent/'data/mean.bin').read_bytes()
    bank = [int.from_bytes(raw[i:i+4], 'little') for i in range(0,len(raw),4)]
    assert len(bank) == N and all(w.bit_count() == 19 for w in bank)
    public_rng = Random(202611301710)
    rng = Random(202611301711)
    shifts = [0] + [public_rng.randrange(M) for _ in range(N-1)]
    samples = 64
    active = 3, 29

    def rows(shifts_here):
        return [sum(((w >> ((a+s) % M)) & 1) << i for i,(w,s) in enumerate(zip(bank,shifts_here,strict=True)))
                for a in range(M)]

    public_rows = rows(shifts)
    pop = [sum((y >> i) & 1 for i in active) for y in public_rows]
    u = F(pop.count(2), M)
    assert pop.count(1) == 2*(19-pop.count(2))
    correction = (H-L)**2 * (P**2-u)/(2*(P-u))
    weights = [((L**2, H*L+correction, H**2)[k])/M for k in pop]
    assert sum(weights) == 1 and all(L**2/M <= w <= H**2/M for w in weights)
    full_collision = sum(weights[j] * weights[k] for j,k in product(range(M),repeat=2)
                         if public_rows[j] == public_rows[k])
    assert full_collision >= sum(w*w for w in weights) >= F(1, M)
    unit = lcm(*(w.denominator for w in weights))
    indices = []
    for _ in range(samples):
        ticket = rng.randrange(unit)
        for addr,w in enumerate(weights):
            ticket -= int(w*unit)
            if ticket < 0:
                indices.append(addr)
                break
    payload, addresses = pack(shifts[1:], 5), pack(indices, 5)
    restored = rows([0]+unpack(payload,N-1,5))
    decoded = [restored[a] for a in unpack(addresses,samples,5)]
    assert decoded == [public_rows[a] for a in indices]
    return dict(bank_sha256=sha256(raw).hexdigest(), active=active, unique_rows=len(set(public_rows)),
                collision_exact=str(full_collision), collision_display=display(full_collision),
                iid_address_collisions_single_active_exact=str((1+(Q-P)**2/(P*(1-P)))/M),
                reports=samples, distinct_reports=len(set(decoded)), setup_bytes=len(payload),
                address_bytes=len(addresses), output_sha256=sha256(b''.join(y.to_bytes(16,'little') for y in decoded)).hexdigest())


if __name__ == '__main__':
    with localcontext() as context:
        context.prec = 60
        print(json.dumps(dict(collision=[collision(k) for k in (1,2)],
                              entropy=[native_entropy(1,m) for m in (1,2,5,6,8,32)],
                              fixed_bank_roundtrip=roundtrip()), indent=2))
