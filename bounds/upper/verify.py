"""Check a five-bit encoder with rational arithmetic. No optimizer is needed."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json
from math import comb, lcm
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O")

ROOT = Path(__file__).resolve().parent
n, M, N = 128, 32, 8128
U = 10**46
# H, L have denominator R. HH, LL and B have denominator S.
R = 247
H, L = 21*13, 11*19
S = R*R
HH, LL, B = H*H, L*L, H*L
pad = F(1, 10**32)
ln2_lo = 2*sum(F(1, j*3**j) for j in range(1, 123, 2))
assert 2*U*F(13, 100)**63/(63*(1-F(13, 100)**2)) < 1
assert 2*(4*sum(F(1,j) for j in range(1,63,2))+31)+1 < 200


def logu(x, y):
    """Natural log of x/y in units of 1/U, absolute error below 200 units."""
    assert x > 0 and y > 0 and 8*abs(x-y) <= x+y
    t = (x-y)*U//(x+y)
    t2 = t*t//U
    power = total = t
    for j in range(3, 63, 2):
        power = power*t2//U
        total += power//j
        if power == 0:
            break
    return 2*total


def inputs():
    tables = json.loads((ROOT/'tables.json').read_bytes())
    law = json.loads((ROOT/'law.json').read_bytes())
    assert len(tables) == 136 and law['unit'] == U
    assert all(type(x) is int and x > 0 for x in law['ratio']+law['bit'])
    assert len(law['bit']) == 258
    mass = [F(q)*r for (q, _), r in zip(tables, law['ratio'], strict=True)]
    norm = sum(mass)
    assert min(mass) > 0
    probs = [v/norm for v in mass]
    D = lcm(M**n, *(p.denominator for p in probs))
    targets = [M*comb(n,w)*19**w*13**(n-w)*(D//M**n) for w in range(n+1)]
    assert sum(targets) == M*D
    records = []
    for (_, cols), p, a, x, s in zip(tables, probs, law['a'], law['x'], law['s'], strict=True):
        assert len(cols) == n and all(type(v) is int and 0 <= v < 2**M for v in cols)
        assert len(a) == len(x) == len(s) == M
        assert all(type(v) is int and 7*U < 10*v < 13*U for v in a+x+s)
        rows = [sum(((c >> r) & 1) << i for i,c in enumerate(cols)) for r in range(M)]
        weights = [y.bit_count() for y in rows]
        records.append((int(p*D), cols, rows, weights, a, x, s))
    assert sum(z[0] for z in records) == D
    return D, targets, records, law['bit']


def forest(edges, size):
    """Maximum weight spanning forest. Orient towards roots of maximum weighted degree."""
    label = list(range(size))
    adj = [[] for _ in label]
    degree = [0]*size
    for (i,j),v in sorted(edges.items(), key=lambda kv: (kv[1], kv[0]), reverse=True):
        assert i < j and v > 0
        degree[i] += v
        degree[j] += v
        if label[i] == label[j]:
            continue
        adj[i].append((j,v))
        adj[j].append((i,v))
        left,right = label[i],label[j]
        label = [left if k == right else k for k in label]

    def visit(i,parent):
        for j,v in adj[i]:
            if j != parent:
                yield from visit(j,i)
                yield j,i,v
    for tag in sorted(set(label)):
        root = max((i for i,k in enumerate(label) if k == tag), key=degree.__getitem__)
        yield from visit(root,-1)


def subset_sums(array):
    blocks = []
    for start in range(0, M, 8):
        sums = [0]
        for u in array[start:start+8]:
            sums += [z+u for z in sums]
        blocks.append(sums)
    a,b,c,d = blocks
    return lambda mask: a[mask&255]+b[mask>>8&255]+c[mask>>16&255]+d[mask>>24]


def pairs(D, target, records):
    hist = [0]*(n+1)
    shift = [-v*U for v in target]
    mixed = [-v*k*(n-k)*B*U**2 for k,v in enumerate(target)]
    edges = Counter()
    cost = 0
    for mass, cols, rows, w, a, x, s in records:
        fa, fx = subset_sums(a), subset_sums(x)
        total = sum(a)
        mixsum = [0]*M
        state = -M*N*S*U**3
        low, high = 2*U, 0
        for first,second in combinations(cols,2):
            mask = first ^ second
            both = first & second
            # P/(S U) = M minus the sum on matching entries, T/U = sum of x on mixed rows.
            P = M*S*U - LL*(total-fa(mask)) - (HH-LL)*fa(both)
            T = fx(mask)
            assert mask and P > 0 and T > 0
            c = P*U//(S*T)
            low,high = min(low,c), max(high,c+1)
            state += P*logu(P,B*T)*U
            while mask:
                bit = mask & -mask
                mixsum[bit.bit_length()-1] += c
                mask ^= bit
        assert 5*low > 4*U and 10*high < 11*U
        for r,k in enumerate(w):
            assert 100*(x[r]*low*S-a[r]*U*LL) > U**2*S
            assert 100*(a[r]*U*HH-x[r]*high*S) > U**2*S
            hist[k] += mass
            shift[k] += mass*a[r]
            mixed[k] += mass*x[r]*mixsum[r]*S
            E = comb(k,2)*HH+comb(n-k,2)*LL
            Z = E+k*(n-k)*B
            state += s[r]*Z*U**2 + a[r]*E*logu(a[r],s[r])*U
            state += x[r]*mixsum[r]*S*logu(x[r],s[r])
            for i,j in enumerate(w):
                if j > k:
                    z = (rows[r] & rows[i]).bit_count()
                    count = z*(n-k-j+z)+(k-z)*(j-z)
                    if count:
                        edges[k,j] += mass*count
        cost += mass*state
    assert min(hist) > 0 and mixed[0] == mixed[n] == 0
    A = max(F(abs(v),h*U) for v,h in zip(shift,hist))
    err = [F(abs(v),S*U**2)+h*(400000*A+F(10000,U)) for v,h in zip(mixed,hist)]
    arcs = list(forest(edges,n+1))
    assert len(arcs) == n-2 and {i for a,b,_ in arcs for i in (a,b)} == set(range(1,n))
    tau = F(0)
    for child,parent,capacity in arcs:
        tau = max(tau,err[child]/capacity)
        err[parent] += err[child]
    assert A < F(1,10**45) and 50*A+31*tau < pad
    return F(cost,D*M*N*S*U**3)+F(10000,U)+2*pad


def column(mask,w,a,x,beta):
    classes = [2*k+((mask>>r)&1) for r,k in enumerate(w)]
    z = [u*beta[c]*(H if c%2 else L) for u,c in zip(x,classes)]
    guard = 10**29
    limit = [v*HH*(guard-1) for v in a]
    den = U*S*guard
    left, weight = M*den, sum(z)
    clipped = set()
    while True:
        assert left > 0 and weight > 0
        new = [i for i,v in enumerate(z) if i not in clipped and left*v > limit[i]*weight]
        if not new:
            break
        for i in new:
            clipped.add(i)
            left -= limit[i]
            weight -= z[i]
    g = [limit[i]*U//den if i in clipped else v*left*U//(den*weight) for i,v in enumerate(z)]
    assert 0 <= M*U-sum(g) < M
    g[0] += M*U-sum(g)
    return classes,g


def singletons(D,target,records,beta):
    residual = [-v*q*U for k,v in enumerate(target) for q in ((n-k)*L,k*H)]
    edges = Counter()
    cost = 0
    d = int(U*pad)
    assert F(d,U) == pad
    for mass,cols,_,w,a,x,s in records:
        state = 0
        for mask in cols:
            cls,g = column(mask,w,a,x,beta)
            counts = Counter(cls)
            for i,j in combinations(sorted(counts),2):
                edges[i,j] += mass*counts[i]*counts[j]
            for k,u,ar,sr in zip(cls,g,a,s):
                residual[k] += mass*R*u
                assert (ar+d)*LL < (u-d)*S and (u+d)*S < (ar-d)*HH
                ref = sr*(H if k%2 else L)
                state += u*R*logu(u*R,ref)+(ref-u*R)*U
        cost += mass*state
    arcs = list(forest(edges,258))
    assert len(arcs) == 255
    for child,parent,capacity in arcs:
        assert 31*abs(residual[child]) < d*R*capacity
        residual[parent] += residual[child]
        residual[child] = 0
    assert not any(residual)
    return F(cost,D*M*n*R*U**2)+F(10000,U)+2*pad


def main():
    D,target,data,beta = inputs()
    c2 = pairs(D,target,data)
    c1 = singletons(D,target,data,beta)
    print("136 tables, 1,105,408 pairs of columns, 17,408 individual columns")
    print("Both repairs move each density by less than 10^-32. Privacy checked.")
    for k,upper in enumerate((c1,c2),1):
        micro = upper*10**6/ln2_lo
        assert 0 < micro < F("9.43075")
        ceil = -((-micro*10**15)//1)
        print(f"Size {k} upper (microbits) <= {ceil//10**15}.{ceil%10**15:015d}")
    print("PASS")


if __name__ == '__main__':
    main()

