"""Check the cyclic tables at two addresses and enumerate a four-column example."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb, lcm
from pathlib import Path
import json

import numpy as np


HERE = Path(__file__).resolve().parent
REFERENCE_TABLE = HERE.parent / 'data/baseline.bin'
SCALE = 10**21


def log_interval(x, terms=40):
    assert x > 0
    if x < 1:
        lo, hi = log_interval(1 / x, terms)
        return -hi, -lo
    z = (x - 1) / (x + 1)
    lo = 2 * sum(z ** (2 * k + 1) / (2 * k + 1) for k in range(terms))
    hi = lo + 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z * z))
    return lo, hi


LN2 = log_interval(F(2))


def average_logs(atoms, denominator):
    lo = hi = F(0)
    for (coefficient, arg), multiplicity in atoms.items():
        lower, upper = log_interval(arg)
        lo += multiplicity * coefficient * lower
        hi += multiplicity * coefficient * upper
    candidates = [x / (denominator * y) for x in (lo, hi) for y in LN2]
    return min(candidates), max(candidates)


def round_out(interval):
    lo, hi = interval
    return [int(lo * SCALE // 1), -int(-hi * SCALE // 1)]


def negate(interval):
    return -interval[1], -interval[0]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def intersect(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def orbit(word, size):
    bit_mask = (1 << size) - 1
    return [((word << s) & bit_mask) | (word >> (size - s)) for s in range(size)]


def deviations(p, q, size):
    h, l = q / p, (1 - q) / (1 - p)
    k = int(p * size)
    assert k == p * size
    delta = {}
    for overlap in range(max(0, 2 * k - size), k):
        u = F(overlap, size)
        delta[overlap] = (1 - h**2 * u - l**2 * (1 - 2 * p + u)) / (2 * (p - u)) - h * l
        assert delta[overlap] == (h - l)**2 * (p**2 - u) / (2 * (p - u))
    return h, l, delta


def fixed_address(words, size, p, q, address):
    h, l, delta = deviations(p, q, size)
    n, k = len(words), int(p * size)
    prior_size = n + comb(n, 2)
    assert all(word.bit_count() == k for word in words)
    orbits = np.array([orbit(word, size) for word in words], dtype=np.uint32)
    bits = ((orbits >> address) & 1).astype(bool)
    assert np.all(bits.sum(axis=1) == k)
    unit = lcm(*(d.denominator for d in delta.values()))
    integer_delta = np.zeros(size + 1, dtype=np.int64)
    for overlap, d in delta.items():
        integer_delta[overlap] = int(unit * d)
    assert size**2 * max(abs(int(x)) for x in integer_delta)**2 < 2**63
    endpoints = np.zeros((n, size), dtype=np.int64)
    mixed_hist = np.zeros(size + 1, dtype=np.int64)
    relative_hist = np.zeros(size + 1, dtype=np.int64)
    same_edge, edge_projections = 0, 0
    for i, j in combinations(range(n), 2):
        overlap = np.bitwise_count(orbits[i, :, None] & orbits[j, None, :])
        assert int(overlap.max()) < k
        assert all(l**2 <= h * l + delta[int(u)] <= h**2 for u in np.unique(overlap))
        mixed = bits[i, :, None] ^ bits[j, None, :]
        drawn = integer_delta[overlap] * mixed
        assert int(drawn.sum()) == 0
        m_i, m_j = drawn.sum(axis=1), drawn.sum(axis=0)
        endpoints[i] += m_i
        endpoints[j] += m_j
        same_edge += int((drawn * drawn).sum())
        edge_projections += sum(int(x)**2 for x in m_i) + sum(int(x)**2 for x in m_j)
        mixed_hist += np.bincount(overlap[mixed], minlength=size + 1)
        relative_hist += np.bincount(overlap[0], minlength=size + 1)
    assert relative_hist.sum() == comb(n, 2) * size
    assert np.array_equal(mixed_hist, 2 * (k - np.arange(size + 1)) * relative_hist)
    assert np.all(endpoints.sum(axis=1) == 0)
    projection_sum = sum(int(x)**2 for x in endpoints.flat)
    # Each conditional expectation m_i uses a factor 1/size, followed by averaging over i.
    total_variance = F(same_edge * size - edge_projections + projection_sum,
                       size**3 * unit**2)
    average_variance = total_variance / prior_size**2
    assert average_variance >= 0
    atoms = Counter({(h * l + d, (h * l + d) / (h * l)): int(mixed_hist[u])
                     for u, d in delta.items() if mixed_hist[u]})
    upper = average_logs(atoms, size**2 * prior_size)
    ratio_box = (l**2, h**2)
    correction = (average_variance / (2 * ratio_box[1] * LN2[1]),
                  average_variance / (2 * ratio_box[0] * LN2[0]))
    return dict(inputs=prior_size, variance=average_variance, log_simulator=upper,
                correction=correction, gap=add(upper, negate(correction)),
                mixed=[int(x) for x in mixed_hist],
                variance_terms=[F(same_edge, size**2 * unit**2),
                                F(edge_projections, size**3 * unit**2),
                                F(projection_sum, size**3 * unit**2)])


def small_case():
    words = [0b00001111, 0b00110011, 0b01010101, 0b00010111]
    size, p, q, n = 8, F(1, 2), F(3, 5), len(words)
    projected = fixed_address(words, size, p, q, 0)
    assert projected == fixed_address(words, size, p, q, 3)
    h, l, delta = deviations(p, q, size)
    shifts = [orbit(w, size) for w in words]
    inputs = [(i,) for i in range(n)] + list(combinations(range(n), 2))
    correction, direct_t, direct_y, simulator = (Counter() for _ in range(4))
    conditional = Counter()
    variance = F(0)
    for row in product(*shifts):
        output = tuple(w & 1 for w in row)
        factors = [h if b else l for b in output]
        raw, sim = [], []
        for x in inputs:
            if len(x) == 1:
                raw.append(factors[x[0]])
                sim.append(raw[-1])
            else:
                i, j = x
                raw.append(factors[i] * factors[j])
                sim.append(raw[-1] + (delta[(row[i] & row[j]).bit_count()] if output[i] != output[j] else 0))
            conditional[x, output] += sim[-1]
        g, z = sum(sim) / len(inputs), sum(raw) / len(inputs)
        variance += (g - z)**2
        correction[g, g / z] += 1
        for s_x, r_x in zip(sim, raw, strict=True):
            direct_t[s_x, s_x / g] += 1
            direct_y[r_x, r_x / z] += 1
            simulator[s_x, s_x / r_x] += 1
    shift_count = size**n
    assert len(conditional) == len(inputs) * 2**n
    for (x, y), mass in conditional.items():
        desired = F(1)
        for i, b in enumerate(y):
            probability = q if i in x else p
            desired *= probability if b else 1 - probability
        assert mass / shift_count == desired
    assert variance / shift_count == projected['variance']
    d = average_logs(correction, shift_count)
    u = average_logs(simulator, shift_count * len(inputs))
    direct = add(average_logs(direct_t, shift_count * len(inputs)),
                 negate(average_logs(direct_y, shift_count * len(inputs))))
    assert intersect(u, projected['log_simulator'])
    assert projected['correction'][0] <= d[0] <= d[1] <= projected['correction'][1]
    assert intersect(direct, add(u, negate(d)))
    return dict(words=words, exact_conditionals=len(conditional), independent_shift_states=shift_count,
                correction_exact_logs=round_out(d), gap_direct_exact_logs=round_out(direct),
                gap_from_correction_exact_logs=round_out(add(u, negate(d))),
                correction_taylor=round_out(projected['correction']),
                variance_fraction=str(projected['variance']))


def finite_case(path, n):
    data = path.read_bytes()[:4 * n]
    assert len(data) == 4 * n
    words = [int.from_bytes(data[i:i+4], 'little') for i in range(0, len(data), 4)]
    p, q = F(19, 32), F(21, 32)
    audit = fixed_address(words, 32, p, q, 0)
    assert audit == fixed_address(words, 32, p, q, 11)
    pair_multiplier = F(audit['inputs'], comb(n, 2))
    pair_simulator = tuple(x * pair_multiplier for x in audit['log_simulator'])
    pair_correction = tuple(x * pair_multiplier**2 for x in audit['correction'])
    pair_variance = audit['variance'] * pair_multiplier**2
    low, high = ((1 - q) / (1 - p))**2, (q / p)**2
    correction_slope = pair_variance * (1 / low + (high - low) / (2 * low**2)) / LN2[0]
    assert pair_simulator[0] > correction_slope
    return dict(file=path.name, first_words=n, audit_addresses=[0, 11], sha256_first_words=sha256(data).hexdigest(),
                prior_size=audit['inputs'], variance_fraction=str(audit['variance']),
                variance_decimal=float(audit['variance']),
                variance_edge_marginal_squares_projected_sum=list(map(float, audit['variance_terms'])),
                simulator=round_out(audit['log_simulator']), correction_taylor=round_out(audit['correction']),
                actual_gap=round_out(audit['gap']),
                pairs_only=dict(variance_fraction=str(pair_variance), simulator=round_out(pair_simulator),
                                correction_taylor=round_out(pair_correction),
                                actual_gap=round_out(add(pair_simulator, negate(pair_correction))),
                                correction_derivative_upper=round_out((correction_slope, correction_slope))[1]))


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('banks', type=Path, nargs='*')
    parser.add_argument('--small-only', action='store_true')
    args = parser.parse_args()
    finite = [] if args.small_only else [finite_case(path, 128) for path in args.banks or [REFERENCE_TABLE]]
    print(json.dumps(dict(outward_integer_unit='1e-21 bits', finite=finite, small=small_case()), indent=2))
