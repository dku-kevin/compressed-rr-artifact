"""Reproduce finite checks for the fixed-budget address bounds (Python 3.10+).

The toy flow cuts and rounding probabilities are exact. The toy example uses a
different candidate law outside the regime of Part H. See verify_frontier.py
for the independent candidates used there. For the two limiting
examples we enclose C numerically. A finite ceiling check alone does not
certify a codec for that particular n and k.
"""

from collections import defaultdict
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from itertools import combinations
from math import ceil, lcm, prod


def require(test, message):
    if not test:
        raise AssertionError(message)


def rounded_pairs(s):
    """Enumerate the two-coordinate rounding tree with sum exactly two."""
    require(sum(s) == 2 and all(0 <= v <= 1 for v in s), "Initial marginals")
    pairs = defaultdict(F)

    def walk(t, mass):
        active = [i for i, v in enumerate(t) if 0 < v < 1]
        if not active:
            selected = tuple(i for i, v in enumerate(t) if v == 1)
            require(len(selected) == 2, "Wrong number of groups")
            pairs[selected] += mass
            return
        i, j = active[:2]
        lo, hi = max(-t[i], t[j] - 1), min(1 - t[i], t[j])
        for shift, prob in [(lo, hi / (hi - lo)), (hi, -lo / (hi - lo))]:
            u = t.copy()
            u[i] += shift
            u[j] -= shift
            walk(u, mass * prob)

    walk(s, F(1))
    require(sum(pairs.values()) == 1, "Rounding normalization")
    for i, target in enumerate(s):
        require(sum(v for ij, v in pairs.items() if i in ij) == target, "Marginal")
    for i, j in combinations(range(len(s)), 2):
        require(pairs[i, j] <= s[i] * s[j], "Pairwise negative correlation")
    return pairs


def subset_sums(values):
    result = [0]
    for value in values:
        result += [z + value for z in result]
    return result


def check_toy():
    """Separate finite construction at n=4, k=3, outside the 2k <= n regime of Part H."""
    n, k = 4, 3
    p, q = F(2, 5), F(1, 2)
    rows = range(2**n)
    inputs = [x for x in rows if 1 <= x.bit_count() <= k]
    laws = [[prod((q if x >> i & 1 else p) if y >> i & 1
                  else (1 - q if x >> i & 1 else 1 - p) for i in range(n))
             for y in rows] for x in inputs]
    require(all(sum(law) == 1 for law in laws), "Native law")
    maxima = list(map(max, zip(*laws)))
    C = sum(maxima)
    # U = (3/2)^(9/5) > 2, so this is the distinct-group case.
    require(ceil(C) == 2 and F(3, 2)**9 > 2**5, "Wrong branch")
    R = [m / C for m in maxima]
    groups = [[y for y in rows if y.bit_count() >= k],
              [y for y in rows if y.bit_count() <= 1]]
    groups.extend([y] for y in rows if 1 < y.bit_count() < k)
    masses = [sum(R[y] for y in group) for group in groups]
    pairs = rounded_pairs([2 * v for v in masses])
    tables = defaultdict(F)
    for (i, j), prob in pairs.items():
        for y in groups[i]:
            for z in groups[j]:
                tables[y, z] += prob * R[y] * R[z] / (masses[i] * masses[j])
    require(sum(tables.values()) == 1, "Candidate law")
    for y in rows:
        require(sum(v for yz, v in tables.items() if y in yz) == 2 * R[y],
                "Wrong row inclusion probability")

    # Scale every probability to a common integer denominator. The subset
    # transform computes the mass of tables with both rows in each event.
    den = lcm(*(v.denominator for seq in [*laws, R, tables.values()] for v in seq))
    count = 1 << len(rows)
    inside = [0] * count
    for (y, z), v in tables.items():
        inside[(1 << y) | (1 << z)] = int(v * den)
    for y in rows:
        bit = 1 << y
        for E in range(count):
            if E & bit:
                inside[E] += inside[E ^ bit]
    hit = [den - v for v in reversed(inside)]
    ref = subset_sums([int(v * den) for v in R])
    masks = [sum(1 << y for y in group) for group in groups]
    factor = den ** (len(groups) - 1)
    for E, z in enumerate(ref):
        miss = den - hit[E]
        require(miss * factor <= prod(den - 2 * ref[E & m] for m in masks),
                "Product bound")
        require(miss * den <= 2 * (den - z)**2, "Pair miss bound")
        require(10 * (hit[E] - z) >= min(z, den - z), "Uniform hit gap")
    for x, law in zip(inputs, laws):
        F_x = sum(1 << y for y in rows if law[y] == maxima[y])
        require(sum(bool(F_x & m) for m in masks) == 1, "Maximizer groups")
        for E, required in enumerate(subset_sums([int(v * den) for v in law])):
            require(inside[E] * den <= 4 * ref[E] * ref[E & ~F_x], "Two hits")
            require(hit[E] >= required, ("Failed flow cut", x, E))
    print(f"Separate dependent-sampling example outside Part H: n={n}, k={k}, p={p}, q={q}, C={C}, M=2. "
          f"{len(groups)} groups, {count:,} events, "
          f"{len(inputs)*count:,} exact flow cuts passed.")


def positive_power(x, exponent):
    """Use only positive products so directed rounding is preserved."""
    value = Decimal(1)
    while exponent:
        if exponent & 1:
            value *= x
        x *= x
        exponent //= 2
    return value


def enclose_C(n, k, a):
    """p=1/4 and epsilon=(a/3) ln 2. Certify the root bracket by integers."""
    with localcontext() as ctx:
        ctx.prec = 90
        scale, m = 10**70, 3*k
        seed = int((Decimal(2).ln() * a / m).exp() * scale)
        require(seed**m <= (2**a) * scale**m < (seed+1)**m, "Root bracket")
        lo, hi = Decimal(seed) / scale, Decimal(seed+1) / scale

        def partial(t, opposite, rounding):
            # H increases and L decreases in t. The denominators are exact.
            ctx.rounding = rounding
            H, L = 4*t / (3+t), 4 / (3+opposite)
            pmf = positive_power(Decimal("0.75"), n)
            mass = total = Decimal(0)
            power = Decimal(1)
            for w in range(k):
                mass += pmf
                total += pmf * (power if w else L)
                power *= H
                pmf = pmf * (n-w) / (3*(w+1))
            return mass, total, power

        mass_lo, total_lo, u_lo = partial(lo, hi, ROUND_FLOOR)
        mass_hi, total_hi, u_hi = partial(hi, lo, ROUND_CEILING)
        upper = total_hi + u_hi * (1 - mass_lo)
        ctx.rounding = ROUND_FLOOR
        lower = total_lo + u_lo * max(0, 1 - mass_hi)
        require(0 <= upper - lower < Decimal("1e-60"), "Enclosure too wide")
        return lower, upper


def check_limits():
    print("p=1/4. Enclosure widths below 1e-60. Both limits equal 2.")
    for a, name in [(8, "dense"), (4, "sparse")]:
        previous_gap = Decimal(1)
        for k in (32, 64, 128, 256, 512):
            n = 2*k if a == 8 else k*k
            lo, hi = enclose_C(n, k, a)
            require((2 < lo <= hi < 3) if a == 8 else (1 < lo <= hi < 2),
                    "Unexpected side of integer limit")
            gap = max(abs(hi - 2), abs(lo - 2))
            require(gap < previous_gap, "Nondecreasing distance to 2")
            previous_gap = gap
            print(f"{name} epsilon=({a}/3)ln2 n={n:6d} k={k:3d} "
                  f"C={lo:.18f} ceil(C)={ceil(lo)}")


def check_historical():
    p, q, n, k = F(19, 32), F(21, 32), 128, 2
    H, L = q/p, (1-q)/(1-p)
    ratio = H/L
    require(p*ratio / (1-p+p*ratio) == q, "Fixed-budget parametrization")
    p0, p1 = (1-p)**n, n*p*(1-p)**(n-1)
    C = L*p0 + H*p1 + H**k*(1-p0-p1)
    # C>1 forbids one address. The two-candidate rule is valid since
    # |v_x(y1)-v_x(y2)| <= H^2-L^2 < 1 for every x, y1, y2.
    require(1 < C < 2 and H**k - L**k < 1, "Historical output check")
    with localcontext() as ctx:
        ctx.prec = 60
        eps = k * (Decimal(ratio.numerator)/ratio.denominator).ln()
        limit = (eps * (1 - Decimal(19)/32)).exp()
        print(f"Historical n={n}, k={k}, p={p}, q={q}, epsilon=2 ln({ratio})"
              f"={eps:.15f}, H^2-L^2={H**2-L**2}, M_out=2.")
        print(f"Same total epsilon, sparse limiting C={limit:.15f}.")


if __name__ == "__main__":
    check_toy()
    check_limits()
    check_historical()
