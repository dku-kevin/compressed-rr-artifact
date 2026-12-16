"""Excess information and top-two gain under a common prior on ten domains.

Run python -IB relabel/common_prior.py from the repository root.
Uses only the standard library. All bounds and comparisons use integer arithmetic
or fractions. The JSON intervals are outward rounded in units of 10^-12 bit.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
import json
from math import ceil, comb, floor
from pathlib import Path
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--bank",choices=("baseline","mean","capped"),default="capped")
parser.add_argument("--all-layouts",action="store_true",help="include cyclic 16 and 64 as well as both 32-selector schemes")
parser.add_argument("--published-masks", type=Path,
                    help="use masks generated from the published host names by reproduce.py")
parser.add_argument("--artifact", type=Path, default=Path(__file__).resolve().parents[1])
parser.add_argument("--degree", type=int, default=14, choices=range(12, 25))
args = parser.parse_args()
if args.published_masks and (args.bank != "baseline" or args.all_layouts):
    parser.error("the published-name check uses --bank baseline and the two 32-choice layouts")
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
root = args.artifact.resolve()
layout = root / "relabel" / "data"
sys.path.insert(0, str(root / "relabel"))
import audit as a
import top2 as t


def read(path):
    return json.loads((root / path).read_text(encoding="utf-8"))


coords = read(args.published_masks.resolve() if args.published_masks else "data/domain_masks.json")
hosts = read("data/hosts.json")["strict"]["domains"]
hosts = sorted(((row["count"], row["domain"]) for row in hosts), reverse=True)
total = sum(n for n, d in hosts)
assert len(hosts) == 10 and total == 74850441 and hosts[0][0]*t.B > hosts[1][0]*t.A
assert all(len(coords[d]) == 32 for n, d in hosts)
viable = [(n, d) for n, d in hosts[1:] if n*t.A >= hosts[1][0]*t.B]
assert len(viable) == 4
original = read("relabel/top2.json")
words, costs, overlaps, _, _ = a.bank_data(args.bank)
assert a.H == t.H and a.L == t.L and a.M == t.M == 32

# At a fixed transcript, the score of domain d is its likelihood
# times its count. Thus a centered score is measured in units 1/R.
R = t.UNIT*total
K = args.degree
N = 32**20  # at most 20 phases, unused phases padded by independence
ID = [1]+[0]*K
BINOM = [[comb(i, j) for j in range(i+1)] for i in range(K+1)]
r = max(1-t.B, t.A-1)
assert 0 < r < 1
# Two Taylor remainders, one for each mixture density.
tail = 2*r**(K+1)/(K*(K+1)*(1-r))


def merge(A, B):
    """Unnormalized moments of a sum over a product of two counting measures."""
    if A is ID:
        return B
    if B is ID:
        return A
    result = []
    for i in range(K+1):
        m = 0
        for j, binom in enumerate(BINOM[i]):
            m += binom*A[j]*B[i-j]
        result.append(m)
    return result


def combine(items):
    result = ID
    for vector in items:
        result = merge(result, vector)
    return result


def weighted(items):
    result = [0]*(K+1)
    for count, vector in items:
        for i, v in enumerate(vector):
            result[i] += v*count
    return result


@lru_cache(None)
def powers(v):
    return [v**j for j in range(K+1)]


def moment(es, real):
    """Exact mixture moments. Check the observed overlap structure at runtime.

    Combine identical marked sets only for mixture moments. The guessing
    calculation keeps the corresponding domains distinct.
    """
    masses = Counter()
    for pair, n in es:
        masses[tuple(sorted(pair))] += n
    degree = Counter(i for pair in masses for i in pair)
    assert len(degree) <= 20
    shared = {i for i, deg in degree.items() if deg > 1}
    singles, graph = [], defaultdict(list)
    leaves = defaultdict(list)
    for e, mass in masses.items():
        assert 1 <= len(e) <= 2 and len(set(e)) == len(e)
        keys, hists = t.histograms(words, e, mass, shared, real)

        def hist(h):
            return weighted((n, powers(v-t.UNIT*mass)) for v, n in h.items())

        if len(keys) == 0:
            singles.append(hist(hists[()]))
        elif len(keys) == 1:
            leaves[keys[0]].append([hist(hists[(i,)]) for i in range(32)])
        else:
            assert len(keys) == 2
            i, j = keys
            graph[i].append((j, hists, mass, False))
            graph[j].append((i, hists, mass, True))

    # Shared coordinates form a forest. Condition on the parent's phase
    # and sum child moments over phases with the same edge score.
    seen = set()
    def branch(i, parent):
        assert i not in seen
        seen.add(i)
        rows = [combine(v) for v in zip(*leaves[i], strict=True)] if leaves[i] else [ID]*32
        for j, h, mass, reverse in graph[i]:
            if j == parent:
                continue
            child = branch(j, i)
            for x in range(32):
                groups = defaultdict(list)
                for y in range(32):
                    f = h[y, x] if reverse else h[x, y]
                    v = next(iter(f))
                    assert f[v] == 1 and len(f) == 1
                    groups[v].append(child[y])
                other = weighted(
                    (1, merge(powers(v-t.UNIT*mass), [sum(u) for u in zip(*sub)]))
                    for v, sub in groups.items())
                rows[x] = merge(rows[x], other)
        return rows

    for i in sorted(shared):
        if i not in seen:
            singles.append([sum(u) for u in zip(*branch(i, None))])
    values = combine(singles)
    assert values[0] == 32**len(degree) and values[1] == 0
    return [v*32**(20-len(degree)) for v in values]


def polynomial(vals, count):
    """Mean of the Taylor polynomial of x ln x at 1, with zero linear mean."""
    assert vals[0] == count*N and vals[1] == 0
    return sum(F((-1)**j*vals[j], j*(j-1)*R**j*vals[0]) for j in range(2, K+1))


@lru_cache(None)
def edge(e):
    """Integer variance decomposition for an independent check of degree two."""
    i, j = e
    vs = {i: [0]*32, j: [0]*32}
    sq = 0
    for d, k in enumerate(overlaps[e]):
        y = words[j]
        mixed = words[i] ^ (((y >> d) | (y << (32-d))) & 0xffffffff)
        w = a.weights[k]
        sq += mixed.bit_count()*w*w
        while mixed:
            b = (mixed & -mixed).bit_length()-1
            mixed &= mixed-1
            vs[i][b] += w
            vs[j][(b+d) % 32] += w
    assert all(sum(v) == 0 for v in vs.values())
    diag = 32*sq-sum(z*z for v in vs.values() for z in v)
    assert diag >= 0
    return diag, vs


def pair_statistics(es):
    """Mean simulation cost and exact E_R[(g_pi-z_pi)^2] from pair overlaps."""
    mass = Counter()
    for e, n in es:
        if len(e) == 2:
            mass[tuple(sorted(e))] += n
    m = lo = hi = 0
    vertices = {}
    for e, n in mass.items():
        l, h = costs[e]
        lo += n*l
        hi += n*h
        diag, vs = edge(e)
        m += diag*n*n
        for i, v in vs.items():
            u = vertices.setdefault(i, [0]*32)
            for j in range(32):
                u[j] += v[j]*n
    m += sum(z*z for v in vertices.values() for z in v)
    return lo, hi, F(m, 32**3*a.D**2*total**2)


def mapped(c, g, prior):
    return [(tuple(g[i] for i in coords[d][c]), n) for n, d in prior]


def top(c, g, real):
    return F(hosts[0][0]+t.expected_second(words, mapped(c, g, viable), real), total)


def interval(lo, hi, corr, count):
    assert corr > tail and a.lo2 > 0
    denom = count*32*a.T*total
    low = F(lo, denom)-(corr+tail)/a.lo2
    high = F(hi, denom)-(corr-tail)/a.hi2
    assert 0 < low < high
    return [floor(10**12*low), ceil(10**12*high)]


def report(kind, size):
    path = root / "data/coordinate_permutation.bin" if kind == "xor" else layout / f"cycle_{args.bank}_{size}.bin"
    groups = list(t.maps(path, kind, size))
    assert len(groups) == size
    lo = hi = 0
    corr = gain = F(0)
    by_cohort = []
    for c in range(32):
        native = moment(mapped(c, range(128), hosts), False)
        vals = [0]*(K+1)
        cl = ch = 0
        success = F(0)
        for g in groups:
            es = mapped(c, g, hosts)
            actual = moment(es, True)
            l, h, variance = pair_statistics(es)
            # E_R[z_pi(g_pi - z_pi)] = 0 by exactness given the report.
            assert F(actual[2]-native[2], N*R**2) == variance
            vals = [v+w for v, w in zip(vals, actual, strict=True)]
            cl += l
            ch += h
            success += top(c, g, True)
        delta = polynomial(vals, size)-polynomial(native, 1)
        diff = success/size-top(c, range(128), False)
        by_cohort.append(dict(cohort=c, excess=interval(cl, ch, delta, size),
                              gain_per_million=str(diff*10**6)))
        lo += cl
        hi += ch
        corr += delta
        gain += diff
    gain /= 32
    assert gain >= 0
    if not args.published_masks:
        expected = F(original["banks"][args.bank][kind+str(size)]["top2"])-F(original["native_top2"])
        assert gain == expected
    return dict(excess=interval(lo, hi, corr/32, 32*size), gain_per_million=str(gain*10**6),
                by_cohort=by_cohort)


spec = [("xor",32),("cycle",32)]
if args.all_layouts:
    spec += [("cycle",16),("cycle",64)]
results = {kind+str(size): report(kind,size) for kind,size in spec}
x, y = results["xor32"], results["cycle32"]
if args.bank == "capped" and K == 14:
    assert x["excess"][1] < y["excess"][0]
    assert F(x["gain_per_million"]) < F(y["gain_per_million"])
    assert x["excess"][0] >= 10936980 and x["excess"][1] <= 10937240
    assert y["excess"][0] >= 10988440 and y["excess"][1] <= 10988690
    assert tail/a.lo2 < F('0.000122')/10**6
print(json.dumps(dict(degree=K, units="1e-12 bits and extra successes per million reports",
                      results=results), indent=2))
