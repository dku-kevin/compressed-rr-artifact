"""Exact top-two Bayes success on the published GSA cohort model."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import lcm, prod
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"five_bit"))
from evaluate import A, B, H, L, M, MASKS, KERNEL

PUBLIC = HERE.parent / "data"
SCALE = lcm(*(x.denominator for x in (A, B, H, L, *(H*L+v for v in KERNEL.values()))))


def conditional_scores(physical, masks, mass, common, transcript):
    """Group the possible scores by the shifts shared with other candidates."""
    indices = [i for i,v in enumerate(physical) if v in common]
    atoms = defaultdict(Counter)
    words = [masks[v] for v in physical]
    if len(words) == 2:
        first, second = words
        overlaps = [(first & ((second >> s) | (second << (M-s)))).bit_count() for s in range(M)]
    for shifts in product(range(M), repeat=len(words)):
        bits = [(w >> s) & 1 for w,s in zip(words,shifts,strict=True)]
        likelihood = prod(H if b else L for b in bits)
        if transcript and len(bits) == 2 and bits[0] != bits[1]:
            overlap = overlaps[(shifts[1]-shifts[0]) % M]
            likelihood += KERNEL[overlap]
        score = likelihood * (SCALE * mass)
        assert score.denominator == 1
        atoms[tuple(shifts[i] for i in indices)][int(score)] += 1
    return atoms


def max_sum(counters):
    # Conditional on the shared shifts each score has its own independent shifts.
    # Count the assignments at which each distinct score is the maximum.
    events = defaultdict(list)
    for i, counts in enumerate(counters):
        for score, frequency in counts.items():
            events[score].append((i, frequency))
    cumulative = [0]*len(counters)
    previous = result = 0
    for score, changes in sorted(events.items()):
        for i, frequency in changes:
            cumulative[i] += frequency
        total = prod(cumulative)
        result += score*(total-previous)
        previous = total
    return result


def success(masks, rows, coordinates, transcript):
    counts = {entry['domain']:entry['count'] for entry in rows}
    first, second = sorted(counts,key=counts.get,reverse=True)[:2]
    assert counts[first]*B > counts[second]*A
    names = [n for n in counts if n != first and counts[n]*A >= counts[second]*B]
    total = Fraction(0)
    for c in range(32):
        active = [coordinates[n][c] for n in names]
        degree = Counter(v for pair in active for v in pair)
        common = sorted(v for v,d in degree.items() if d > 1)
        atoms = [conditional_scores(pair, masks, counts[n], common, transcript)
                 for n,pair in zip(names,active,strict=True)]
        accum = 0
        for values in product(range(M),repeat=len(common)):
            shifts = dict(zip(common,values,strict=True))
            counters = [group[tuple(shifts[v] for v in pair if v in shifts)]
                        for group,pair in zip(atoms,active,strict=True)]
            accum += max_sum(counters)
        total += Fraction(accum,SCALE*M**len(degree))
    return (counts[first]+total/32) / sum(counts.values())


def main():
    coordinates = json.loads((PUBLIC/'domain_masks.json').read_text())
    rows = json.loads((PUBLIC/'hosts.json').read_text())['strict']['domains']
    files = {'baseline': MASKS, 'mean': PUBLIC/'mean.bin',
             'capped': PUBLIC/'capped.bin'}
    native = None
    banks = {}
    for name,path in files.items():
        raw = path.read_bytes()
        assert len(raw)==512
        masks = [int.from_bytes(raw[i:i+4],'little') for i in range(0,len(raw),4)]
        direct = success(masks,rows,coordinates,False)
        if native is None:
            native = direct
        assert direct == native
        value = success(masks,rows,coordinates,True)
        assert value >= native
        banks[name] = {'exact_top2':str(value),
                       'gain_percentage_points':float(100*(value-native))}
    result = {'reports_per_session':1,'cohorts':32,'exact_native':str(native),'banks':banks}
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
