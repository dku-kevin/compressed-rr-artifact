"""Exact checks for one-bit sampling with privacy slack.
p=19/32, q=21/32, k=2; all inputs of size 1 or 2.
Public state: two rows; each column independently has joint bits
11 w.p. 6/32, 10 w.p. 13/32, 01 w.p. 13/32, 00 w.p. 0.
Client: count ones of each row on the marked positions; if equal, pick uniformly;
otherwise pick the row with more ones w.p. (1+theta)/2.
"""
if not __debug__: raise RuntimeError("Keep assertions enabled")
from fractions import Fraction as F
from itertools import product, combinations
from math import log

p, q = F(19, 32), F(21, 32)
H, L = q / p, (1 - q) / (1 - p)
Rstar = (H / L) ** 2
col = {(1, 1): F(6, 32), (1, 0): F(13, 32), (0, 1): F(13, 32), (0, 0): F(0)}
theta = {(1, frozenset({1, 0})): F(2, 13),
         (2, frozenset({2, 0})): F(48, 169),
         (2, frozenset({2, 1})): F(8, 39)}

# 1) row marginals
assert sum(col.values()) == 1
assert col[(1, 1)] + col[(1, 0)] == p and col[(1, 1)] + col[(0, 1)] == p


def select_prob(c1, c2, r):
    """probability of choosing row 1 given counts c1, c2 on r marked positions"""
    if c1 == c2:
        return F(1, 2)
    th = theta[(r, frozenset({c1, c2}))]
    return (1 + th) / 2 if c1 > c2 else (1 - th) / 2


# 2) output law on the marked positions (unmarked columns are independent and
#    each row is Bern(p) there, so only the marked block matters)
for r in (1, 2):
    out = {}
    for cols in product(list(col), repeat=r):
        w = 1
        for c in cols:
            w *= col[c]
        if w == 0:
            continue
        row1 = tuple(c[0] for c in cols)
        row2 = tuple(c[1] for c in cols)
        s1 = select_prob(sum(row1), sum(row2), r)
        out[row1] = out.get(row1, 0) + w * s1
        out[row2] = out.get(row2, 0) + w * (1 - s1)
    for y, m in sorted(out.items()):
        target = 1
        for b in y:
            target *= q if b else 1 - q
        assert m == target, (r, y, m, target)
    print('marked block exact for r =', r, sorted((y, str(m)) for y, m in out.items()))

# 3) exhaustive check at n=4: every public state, every input, conditional
#    address probabilities; transcript ratio = max/min over inputs per (state, address)
n = 4
inputs = [frozenset({i}) for i in range(n)] + [frozenset(c) for c in combinations(range(n), 2)]
worst = F(0)
lo, hi = F(1), F(0)
states = 0
for cols in product([c for c in col if col[c] > 0], repeat=n):
    states += 1
    r1 = [c[0] for c in cols]
    r2 = [c[1] for c in cols]
    t = {}
    for x in inputs:
        c1 = sum(r1[i] for i in x)
        c2 = sum(r2[i] for i in x)
        s1 = select_prob(c1, c2, len(x))
        t[x] = (s1, 1 - s1)
        lo = min(lo, s1, 1 - s1)
        hi = max(hi, s1, 1 - s1)
    for a in (0, 1):
        vals = [t[x][a] for x in inputs]
        worst = max(worst, max(vals) / min(vals))
print('n=4 states', states, 'inputs', len(inputs))
print('address probability range', lo, hi)
print('worst transcript ratio', worst, float(worst))
print('R* =', Rstar, float(Rstar), ' ratio/R* =', worst / Rstar, float(worst / Rstar),
      ' ln =', log(worst / Rstar))
assert states==81 and len(inputs)==10
assert worst == F(217,121) == 2 / L ** 2 - 1
assert worst/Rstar==F(11191,10647)

# For a single acceptance trial with reference law Q, a rejection
# has maximum likelihood ratio (2-l)/(2-u) when u<2.
u, l = H ** 2, L ** 2
assert u+l<2 and (2-l)/(2-u) == F(78337,47489) < u/l
print('rejection ratio with reference Q', (2-l)/(2-u))
print('PASS')
