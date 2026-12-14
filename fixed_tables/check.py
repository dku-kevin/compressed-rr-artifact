"""Exact greedy existence bounds and a separate 1,024-coordinate construction."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import hashlib
import json
import random

P, Q = F(19, 32), F(21, 32)
H, L = Q / P, (1-Q) / (1-P)
GAMMA = min((1-L**2)/(H**2-L**2), (H**2-1)/(H**2-L**2) + 2*P-1)
DIR = Path(__file__).resolve().parent


def rotate(word, offset, size):
    return ((word << offset) | (word >> (size-offset))) & ((1 << size)-1)


def greedy_guarantee(size):
    k, t = int(P * size), int(GAMMA * size)
    assert k == size * P and t < k
    bad_sets = sum(comb(k, i) * comb(size-k, k-i) for i in range(t+1, k+1))
    total_sets = comb(size, k)
    # One old column and all its shifts rule out at most size * bad_sets words.
    forbidden_cap = size * bad_sets
    count = (total_sets + forbidden_cap - 1) // forbidden_cap
    assert (count-1)*forbidden_cap < total_sets <= count*forbidden_cap
    return {"addresses": size, "fixed_uplink_bits": (size-1).bit_length(), "subset_size": k,
            "largest_allowed_intersection": t, "bad_sets_one_shift": bad_sets,
            "universe": total_sets, "guaranteed_coordinates": count}


def construct(size, dimension):
    rng = random.Random(751041)
    k, limit = int(P*size), int(GAMMA*size)
    prior_rotations, words = [], []
    tries = 0
    while len(words) < dimension:
        tries += 1
        word = sum(1 << i for i in rng.sample(range(size), k))
        if any((word & earlier).bit_count() > limit for earlier in prior_rotations):
            continue
        words.append(word)
        prior_rotations.extend(rotate(word, shift, size) for shift in range(size))
    return words, tries


def verify(words, size):
    k = int(P*size)
    shifts = [[rotate(word, off, size) for off in range(size)] for word in words]
    assert all(word.bit_count() == k for word in words)
    for orbit in shifts:
        for a in range(size):
            assert sum((row >> a) & 1 for row in orbit) == k
    intersection_counts = [0]*(k+1)
    for i, j in combinations(range(len(words)), 2):
        for other in shifts[j]:
            intersection_counts[(words[i] & other).bit_count()] += 1
    checked = 0
    for count, frequency in enumerate(intersection_counts):
        if not frequency:
            continue
        u = F(count, size)
        v, mixed = 1-2*P+u, P-u
        assert mixed > 0 and u <= GAMMA
        adjustment = (1-H**2*u-L**2*v)/(2*mixed)
        assert L**2 <= adjustment <= H**2
        assert H**2*u + L**2*v + 2*adjustment*mixed == 1
        checked += frequency
    assert checked == len(words)*(len(words)-1)*size//2
    return {"coordinates": len(words), "pair_shift_checks": checked,
            "intersection_counts": {i: n for i, n in enumerate(intersection_counts) if n}}


if __name__ == "__main__":
    dimension, size = 1024, 32
    words, attempts = construct(size, dimension)
    wire = b"".join(word.to_bytes(4, "little") for word in words)
    (DIR / "masks_1024.bin").write_bytes(wire)
    print(json.dumps({"gamma": str(GAMMA), "by_address_count": [greedy_guarantee(m) for m in (32, 64, 96, 128, 256)],
                      "built": {**verify(words, size), "construction_attempts": attempts,
                                "sha256": hashlib.sha256(wire).hexdigest()}}, indent=2))
