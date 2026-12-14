"""Verify the output-weight constraints in the supplement.

The uniform-pair lower bound L0 is a premise proved separately.
No protocol enumeration or numerical optimizer is used.
"""
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise RuntimeError("Do not disable assertions.")

L0 = F("7.99388")
U0 = F("9.43075")
targets = {0: F("0.5490"), 11: F("0.00221")}
cap_target = F("10.0962")
t, scale, n = F(301, 500), 10**6, 128
H, L = F(21, 19), F(11, 13)
ln2_upper = F("0.693147180559946")
# ln 2 = 2 atanh(1/3). Bound denominators in the tail by 41.
partial = sum(F(2, k * 3**k) for k in range(1, 41, 2))
assert partial + F(2, 41 * 3**41) * F(9, 8) < ln2_upper

# Each entry is (test values z, interval centers b) in millionths.
TESTS = {
    0: ((
        -3612305, -3345703, -3196289, -3047852, -2898926, -2757812, -2604004, -2456055,
        -2309814, -2163574, -2016602, -1871338, -1726318, -1581543, -1436035, -1292114,
        -1148071, -1004639, -1000000, -1000000, -1000000, -1000000, -1000000, -1000000,
        -1000000, 1000000, 1000000, 1000000, 1000000, 1000000, 1000000, 1000000,
        1108521, 1246826, 1384277, 1522095, 1659180, 1796021, 1932129, 2068848,
        2204102, 2340088, 2475098, 2610352, 2744629, 2878906, 3013184, 3146973,
        3361328,
    ), (
        -7083435, -6538465, -6232119, -5926983, -5619913, -5327937, -5008341, -4699312,
        -4391939, -4082181, -3767796, -3453079, -3133505, -2806810, -2466665, -2110380,
        -1712046, -1101069, -1000092, -1000061, -1000061, -1000061, -1000061, -1000061,
        -1000061, 999939, 999939, 999939, 999939, 999939, 999939, 999939,
        999939, 999939, 999939, 999939, 999939, 999939, 999939, 999939,
        999939, 999939, 999939, 999939, 999939, 999939, 999939, 999939,
        999939,
    )),
    11: ((
        -1239746, -1147461, -1097168, -1045687, -1015691, -1045240, -1096040, -1166272,
        -1239039, -1190166, -1076663, -971515, -877643, -798907, -443835, -394427,
        -346033, -299189, -258560, -229230, -200313, -167766, -140094, -118304,
        -103717, 208356, 227399, 253138, 283502, 305890, 340743, 383832,
        429364, 476850, 524091, 571210, 936826, 1022122, 1120653, 1224235,
        1169829, 1106769, 1055064, 1022353, 1005019, 1000000, 1033691, 1079590,
        1153809,
    ), (
        -1193534, -1193534, -1193534, -936664, -837848, -741059, -647370, -566113,
        -507453, -449618, -384524, -329181, -285602, -256427, 48993, 48993,
        48993, 48993, 48993, 48993, 48993, 48993, 48993, 48993,
        48993, 367719, 405805, 457282, 518012, 562787, 632492, 718671,
        809735, 904706, 999188, 999188, 999188, 999451,
    )),
}


def by_convolution(k, w):
    # k active bits with probability 21/32, n-k other bits with 19/32.
    return F(sum(comb(k, j) * 21**j * 11**(k-j)
                 * comb(n-k, w-j) * 19**(w-j) * 13**(n-k-w+j)
                 for j in range(max(0, w-n+k), min(w, k)+1)), 32**n)


def distribution(w):
    base = F(comb(n, w) * 19**w * 13**(n-w), 32**n)
    one = base * (w*H + (n-w)*L) / n
    two = base * (comb(w, 2)*H**2 + w*(n-w)*H*L
                  + comb(n-w, 2)*L**2) / comb(n, 2)
    assert one == by_convolution(1, w) and two == by_convolution(2, w)
    p = (1-t)*one + t*two
    assert p > 0
    return p, t*two/p - t


weights = range(n+1)
p, m = zip(*(distribution(w) for w in weights))


def mean(f):
    return sum(p[w]*f(w) for w in weights)


assert sum(p) == 1 and mean(lambda w: m[w]) == 0
q_min = min(m) + t
assert F(1, 2) < q_min and max(m)+t < 1
assert q_min == F(3311,5898)
a = q_min - F(1,2)
kappa = 2 + F(8,3)*a**2 + F(32,9)*a**4
v0 = mean(lambda w: m[w]**2)
assert U0 > t*L0
v = v0 + (U0-t*L0)*ln2_upper/(scale*kappa)


def j(w):
    return min(48, max(0, w-52))


def display(x):
    return f"{int(x*10**10)//10**10}.{int(x*10**10) % 10**10:010d}"


assert set(TESTS) == set(targets)
for d, (Z, B) in TESTS.items():
    assert len(Z) == 49 and len(B) == 49-d
    assert all(type(x) is int for x in Z+B)
    z = [F(x, scale) for x in Z]
    b = [F(x, scale) for x in B]
    a = [x*x-1 for x in z]
    for s, c in enumerate(b):
        for i in range(s, s+d+1):
            a[i] = max(a[i], (z[i]-c)**2)
    assert all(x >= 0 for x in a)
    # Check every possible pair of projected support endpoints.
    for i in range(49):
        assert z[i]**2 <= a[i]+1
        for h in range(i, min(48, i+d)+1):
            s = max(0, h-d)
            assert s <= i <= h <= s+d
            assert all((z[r]-b[s])**2 <= a[r] for r in range(i, h+1))
    moment_sq = mean(lambda w: m[w]*z[j(w)])**2
    cost = mean(lambda w: a[j(w)])
    mass = moment_sq/v - cost
    assert moment_sq > 0 and mass > targets[d]
    print(f"P(D > {d}) > {display(mass)} if U <= 9.43075")
    if d == 11:
        assert cost > 0 and moment_sq > cost*v0
        cap = t*L0 + scale*kappa*(moment_sq/cost - v0)/ln2_upper
        assert cap > cap_target
        print(f"D <= 11 a.s. implies U > {display(cap)}")
print("PASS (assuming the stated uniform-pair lower bound)")

