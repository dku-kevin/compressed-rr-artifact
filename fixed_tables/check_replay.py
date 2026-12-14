"""Read-only cross-check of a regenerated 1024-column table against the archived files.
    python -IB check_replay.py EXPECTED_DIRECTORY
"""
from pathlib import Path
import hashlib
import json
import random
import struct
import sys
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")
here = Path(__file__).resolve().parent
original = Path(sys.argv[1]).resolve(strict=True)
def sha(data):
    return hashlib.sha256(data).hexdigest()
data = (here/'masks_1024.bin').read_bytes()
assert data == (original/'masks_1024.bin').read_bytes()
assert len(data) == 4096 and sha(data) == '80a94fa7cb903a0e2af377064e725701e45aa2b6dbaf08b8a51118190560b1cc'
source = (here/'check.py').read_bytes()
assert sha(source) == '73d5a1d42c2ea3dbc8e60fd3c5dbeaabfe8e0944aa3b46804b05d2f4f09b3f04'
archive = json.loads((original/'results.json').read_bytes())
replay = json.loads((here/'results.rerun.json').read_bytes())
assert archive == replay
masks = struct.unpack('<1024I', data)
assert all(x.bit_count()==19 for x in masks)
# Reverse the rotation direction.  Repeat the candidate word twice and
# right-shift the 64-bit value to extract each of its 32 cyclic windows.
def rotations(word):
    x = word | (word << 32)
    return [(x >> s) & 0xffffffff for s in range(32)]

seed = 751041
rng = random.Random(seed)
accepted = 0
rejects = []
histogram = [0]*33
for t in range(1, 1034):
    candidate = sum(2**r for r in rng.sample(range(32), 19))
    prior = masks[:accepted]
    windows = rotations(candidate)
    if candidate != masks[accepted]:
        violation = next(((i+1, shift, k) for i, old in enumerate(prior)
                         for shift, x in enumerate(windows)
                         if (k := (old & x).bit_count()) > 17), None)
        assert violation
        rejects.append(dict(proposal_1based=t, accepted_column_1based=violation[0],
                            candidate_right_shift=violation[1], overlap=violation[2]))
        continue
    for x in windows:
        for old in prior:
            histogram[(old & x).bit_count()] += 1
    accepted += 1
assert accepted == 1024 and len(rejects) == 9
counts = {str(k): h for k,h in enumerate(histogram) if h}
assert max(map(int,counts)) == 17 and min(map(int,counts)) == 6
assert sum(histogram)==comb(1024,2)*32==16760832
evidence = dict(coordinates=accepted,pair_shift_checks=sum(histogram),
                intersection_counts=counts,construction_attempts=t,sha256=sha(data))
assert evidence == archive['built']
H, L = F(21,19), F(11,13)
for k in map(int, counts):
    # At intersection k there are k double-ones, k-6 double-zeros
    # and 19-k entries in each mixed class.
    C = (32-k*H**2-(k-6)*L**2)/(2*(19-k))
    assert L**2 <= C <= H**2
    assert k*H**2+(k-6)*L**2+2*(19-k)*C==32
print(json.dumps(dict(evidence=evidence, rejections=rejects), indent=2))
