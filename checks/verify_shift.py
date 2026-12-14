"""Exact finite check of the two-half transfer with the shifted reference law of Part H.3.

Run with Python 3.10 or later using python -B verify_shift.py.
The example has n=4, k=2, p=9/20, q=11/20, p0=1/2 and two independent halves of
four rows. Each column in a half is uniform among the six masks of
weight two. The finite thresholds below are checked directly. They
are not assertions about the sufficient asymptotic thresholds.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product


N, K, M = 4, 2, 8
HALF = M // 2
ROWS = range(1 << N)
INPUTS = [x for x in ROWS if 1 <= x.bit_count() <= K]
P, Q = F(9,20), F(11,20)
H, L = Q / P, (1 - Q) / (1 - P)
BASE = F(1, len(ROWS))
DELTA, CENTRAL = F(43,100), F(1, 4)


def native(x, y):
    return H ** (x & y).bit_count() * L ** (x & ~y).bit_count()


def common(y):
    return (2*P)**y.bit_count() * (2-2*P)**(N-y.bit_count())
def likelihood(x,y):
    return common(y)*native(x,y)
def half_counts():
    """Collapse row permutations, preserving their exact multiplicity."""
    masks = list(combinations(range(HALF), HALF // 2))
    counts = Counter()
    for columns in product(masks, repeat=N):
        rows = [sum(1 << j for j, col in enumerate(columns) if i in col)
                for i in range(HALF)]
        counts[tuple(sorted(rows))] += 1
    assert sum(counts.values()) == 6 ** N
    return counts


def prepare():
    counts = half_counts()
    total = sum(counts.values()) ** 2
    scores = {h: [sum(abs(likelihood(x, y) - 1)+abs(native(x,y)-1) for y in h)
                  for x in INPUTS] for h in counts}
    good = {}
    single, other, joint = Counter(), Counter(), Counter()
    for h, g in product(counts, repeat=2):
        if any(s + t > M * DELTA for s, t in zip(scores[h], scores[g])):
            continue
        mass = counts[h] * counts[g]
        good[h, g] = mass
        for y in h:
            single[y] += mass
        for z in g:
            other[z] += mass
        for y, z in product(h, g):
            joint[y, z] += mass
    accepted = sum(good.values())
    assert 0 < accepted < total and single == other
    assert all(good[g, h] == mass for (h, g), mass in good.items())

    # An original row label is uniform among the four entries of a sorted
    # half, including repeated values. Two labels in opposite halves select
    # independently within their respective multisets.
    a = {y: F(single[y], total * HALF) / BASE for y in ROWS}
    a2 = {(y, z): F(joint[y, z], total * HALF ** 2) / BASE ** 2
          for y, z in product(ROWS, repeat=2)}
    for y, z in product(ROWS, repeat=2):
        assert 0 < a2[y, z] == a2[z, y] <= 1
        observed = F(joint[y, z], HALF * single[y])
        assert observed == BASE * a2[y, z] / a[y]
    w = {y: 1 / a[y] for y in ROWS}
    table_weight = {(h, g): sum(w[y] for y in h + g)
                    for h, g in good}
    # The public law multiplies each original table mass by W on G.
    assert sum(good[t] * table_weight[t] for t in good) == M * total
    for y in ROWS:
        assert w[y] * (single[y] + other[y]) == M * total * BASE
    print(f"Accepted {accepted}/{total} ordered tables "
          f"({len(good)} pairs of row multisets)")
    print(f"Cross-half conditional laws checked for {len(a2)} pairs, "
          f"minimum acceptance {min(a2.values())}")
    return counts, total, good, single, a, a2, w, table_weight


def check_input(x, counts, total, good, single, a, a2, w, table_weight):
    v = {y: likelihood(x, y) for y in ROWS}
    central = {y for y in ROWS if abs(native(x,y) - 1) <= CENTRAL}
    beta = BASE * sum(v[y] for y in central)
    assert beta > 0 and BASE * sum(v.values()) == 1
    # Common factors of 1/M cancel in e/B.
    error = {h: sum(w[y] * (1 - v[y]) for y in h) for h in counts}
    eligible = {h: sum(w[y] * v[y] for y in h if y in central)
                for h in counts}
    d, numer = {}, Counter()
    for (h, g), mass in good.items():
        b = eligible[h] + eligible[g]
        assert b > 0
        d[h, g] = (error[h] + error[g]) / b
        for y in h:
            numer[y] += mass * d[h, g]
    mean = {y: numer[y] / single[y] for y in ROWS}
    assert sum(BASE * v[y] * mean[y] for y in central) == 0

    # Sum the transfer over the opposite half. Each address has weight 1/M.
    pair = {(y, z): a[y] * v[z] * (mean[z] - mean[y]) /
            (HALF * beta * a2[y, z]) for y, z in product(central, repeat=2)}
    for (y, z), value in pair.items():
        assert w[y] * v[y] * value == -w[z] * v[z] * pair[z, y]
    transfer = {(y, g): sum(pair[y, z] for z in g if z in central)
                for y in central for g in counts}
    outputs, conditional = Counter(), Counter()
    changed, moved = 0, 0
    for (h, g), mass in good.items():
        changed += d[h, g] != 0
        normalizer = table_weight[h, g]
        address_sum = 0
        has_transfer = False
        for side, opposite in ((h, g), (g, h)):
            for y in side:
                if y in central:
                    shift = transfer[y, opposite]
                    has_transfer |= shift != 0
                    c = d[h, g] + shift
                else:
                    c = 0
                conditional[y] += mass * c
                density = v[y] * (1 + c)
                # A common reference mass times this density gives the
                # transcript mass. The interval proves privacy for every
                # ordered input pair at every address of every table.
                assert L ** K <= density/common(y) <= H ** K
                unnormalized = w[y] * density
                address_sum += unnormalized
                # The public factor W cancels the address denominator M W.
                outputs[y] += mass * unnormalized
        assert address_sum == normalizer
        moved += has_transfer
    assert changed and moved
    for y in ROWS:
        # Both halves give identical conditional sums by exchange symmetry.
        assert conditional[y] == 0
        assert outputs[y] == M * total * BASE * v[y]
    return changed, moved


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions by omitting -O and -OO.")
    data = prepare()
    for x in INPUTS:
        changed, moved = check_input(x, *data)
        print(f"Input {x:04b} passed, {changed} multiset pairs with e != 0, "
              f"{moved} with a nonzero transfer")
    print(f"PASS for all {len(INPUTS)} inputs and {len(ROWS)} reports, "
          f"privacy ratio at most {(H/L) ** K} (exact rational arithmetic)")


if __name__ == "__main__":
    main()
