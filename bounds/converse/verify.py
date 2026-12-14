"""Five-bit lower bound for n=128. See Proof.md.

Run python -IB verify.py. The proof uses only rational arithmetic and
requires no external data.
"""
from fractions import Fraction as Q
from math import comb, isqrt
from functools import lru_cache
import sys

if not __debug__:
    raise RuntimeError("Assertions are required. Run python -IB verify.py")


def sqrt(x):
    """Strict rational upper bound, with error at most 10^-12."""
    assert x >= 0
    return Q(isqrt(int(x * 10**24)) + 1, 10**12)


def fdown(rp):
    """Round the cube root in the diagonal estimate down to 12 places."""
    v = (abs(1 - 2*rp)*rp*(1 - rp))**2
    lo, hi = 0, 10**12
    while hi - lo > 1:
        j = (lo + hi)//2
        if j**3 <= v*10**36:
            lo = j
        else:
            hi = j
    assert lo**3 <= v*10**36 < hi**3
    assert Q(hi, 10**12) < Q(".211")
    return Q(lo, 10**12)


n, r = 128, 31
H, L = Q(21, 19), Q(11, 13)
g, b, h, U = H - L, H*L, H*H, H*H + L*L
p = Q(19, 32)
c = 1 - 2*p
l0 = p*(1 - p)*127/128
la, al, m = l0/r, Q(1, n - 2), Q(1, n - 1)
j0 = b*b/U - h/n
t = 2*Q(".0574")/(n*la)
be, a, k0 = map(Q, (".019", ".115", ".34"))
AA, B0_unscaled, B2, B4 = map(Q, (".0205", ".00000260", ".00020", ".004"))
sg = 2*g*g/(t*b)
C0 = l0*la
const = sg*(C0 - m*l0*l0) - (2*l0 - 4*la)*C0 - 2*l0*la**2
slope = sg*(2*la - 2*m*l0) - (2 - 4*m)*C0 - (2*l0 - 4*la)*2*la - 2*la**2 - 4*m*la*l0
Z0 = (1 - 4*al)*sqrt(1 - 4*l0) + 4*be*H
gamma = 2 - Z0**2/k0
ksig = 4*(1 - 4*al)*Z0/(k0*(sqrt(1 - 4*l0) - Q(1, 10**12)))
fmax = Q(".211")
Tlin = a*a*(3*fmax - 2*a)/1024


# A1. Endpoints of all rectangles used in the unscaled comparison.
MOMENT_L = list(map(Q, ("0", ".05", ".1", ".15", ".20", ".23", ".24", ".25")))
MOMENT_X = list(map(Q, ("0", ".0002", ".0005", ".001", ".002", ".003", ".004",
                  ".005", ".006", ".008", ".01", ".013", ".017", ".022",
                  ".029", ".036", ".045", ".055", ".068", ".081", ".085")))


def plus(*vs):
    return [sum(q) for q in zip(*vs)]


def sca(f, v):
    return [f*q for q in v]


def new_form(dim):
    """Accumulate the lower triangle of a symmetric quadratic form."""
    matrix = [[Q(0)]*dim for _ in range(dim)]

    def prod(f, v, w):
        for i in range(dim):
            for j in range(i + 1):
                matrix[i][j] += f*(v[i]*w[j] + v[j]*w[i])/2

    return matrix, prod


def moment_cell(llo, lhi, dlo, dhi):
    # Coordinates (x,y,z,abs(ell-ell0),1), as in A1.7.
    M, prod = new_form(5)
    x, y, z, A, one = ([Q(int(i == j)) for j in range(5)] for i in range(5))
    sg = 2*g*g/(t*b)
    lam = lhi/r
    R = lam + dhi
    u = la + m*(lhi - l0)
    umin = la + m*(llo - l0)
    D = plus(sca(sqrt(R), z), sca(abs(c), y))
    T = plus(sca(al*sqrt(R), z), sca(abs(al*c + be), y))
    Tin = al + H*be
    # Terms from S and M
    prod(sg*(Q(1, r) - m) - (2 - 4*m)*2*la - (2*lhi - 4*umin)/r - 4*m*la - 2*lhi*m*m, A, A)
    prod(sg - 2*lhi + 4*umin, x, x)
    prod(((-sg*2*lam + 2*lam*min(0, 2*llo - 4*u))/L**2 + sg*2*be*(1 - Q(2, n))/g), y, y)
    prod(-sg*(1 + 2*al)/n, D, D)
    prod(-sg*2*be/n, D, y)
    # Third moment of the column vectors
    Z = ((1 - 4*al)*sqrt(1 - 4*llo) + 4*be*H)**2
    theta = max(k0, Z/2)
    prod(-theta, x, x)
    # remaining M
    prod(-2*lam, D, D)
    prod(-8*lam - 4*R - 4*u, D, T)
    prod(-2*lam*sqrt(Z)/L**2, y, y)
    prod(-2, T, T)
    # G correction
    j = g*g/(3*b)
    bK = plus(sca(lam, D), sca(Q(1, 2), x), sca(lam/L, y))
    bF = plus(bK, sca(Q(2, n), D), sca(Q(4, n), T), sca(2*R + 2*u + 2*Tin, T))
    prod(-2*g/(3*b), y, bF)
    prod(-4*j, T, bK)
    prod(-j/n*(3*lhi + 2*u + 1), D, D)
    prod(-4*j/n*(2*lhi + u + 1), D, T)
    prod(-4*j/n, T, T)
    prod(-j/n*lhi*(lhi + u)**2 + 2*j*umin*(llo*llo/r), one, one)
    prod(-4*j*umin*lam/L**2, y, y)
    # Matching pairs
    B = plus(sca((lhi*lhi/r) + u*u, one), sca(dhi, x), sca(2*Tin, T))
    V = plus(
        sca(U*sqrt(R)/2, x),
        sca(U*lam/(2*L) + 2*h*be*sqrt(R), y), sca(U*(Q(1, r) - m)/4, A),
        sca(U*al*sqrt(R), D),
        sca(t*h/6, B))
    prod(-Q("1.05")/(j0*b), V, V)

    M = [[M[max(i, j)][min(i, j)] for j in range(5)] for i in range(5)]
    M[3][3] += AA
    M[2][2] += B2
    M[4][4] += B0_unscaled
    for j in (1, 3, 0):
        assert isinstance(M[j][j], Q) and M[j][j] > 0
        if j == 0:
            M[4][4] += Q(4, 5)*M[0][0]*dlo**2
            M[0][0] /= 5
        M = [[M[i][a0] - M[i][j]*M[a0][j]/M[j][j]
              for a0 in range(5)] for i in range(5)]
    # B4*z^4 >= B4*(2*s*z^2-s^2). Search only for a rational witness s.
    linear = M[2][4]
    quadratic = M[2][2]
    free = M[4][4]

    def cert(q):
        e = quadratic + 2*B4*q
        w = free - B4*q*q
        return e > 0 and w > 0 and e*w > linear**2

    if cert(Q(0)):
        return
    lo, hi = Q(0), Q(10)
    for _ in range(64):
        q = (lo + hi)/2
        if cert(q):
            return
        e = quadratic + 2*B4*q
        if e <= 0 or e**2*q < linear**2:
            lo = q
        else:
            hi = q
    raise AssertionError((llo, lhi, dlo, dhi))


def high_bound():
    scale, eps = Q(".36"), Q(".15")
    P = Q("1.05")*h/b*(1 + eps)*scale**2
    A = sg*scale - P
    D = (1 + 2*al)/n
    assert A > 0 and 4*D > m
    assert sg*scale*2*be*(1 - Q(2, n))/g - P*4*be**2 - A/(2*r*L**2) > 0
    val = A*MOMENT_X[-1]**2 - sg*scale*(D**2/(4*(4*D - m)) + be*H/(2*n))
    val -= P*(al*al/4 + (m/4)**2)
    val -= Q("1.05")/b*(1 + 1/eps)*(b/2 + U**2/(16*j0))*(la - m*l0)**2
    assert slope > 0 and val > const + slope*(Q(1, 4) - l0) + gamma*Tlin
    return val


def verify_moments():
    assert MOMENT_X[-1] == Q(".085")
    assert j0 > 0 and gamma > 0 and ksig > 0
    assert 0 < la - m*l0 and 0 < al < Q(1, 4)
    F = 1 + 2*(al + be*H) + la + m*(Q(1, 4) - l0)
    chi = (la - m*l0)*max(1, U/(4*j0))
    assert 1 + 2*(al + be*H) + m/4 < F
    assert t*(F + chi) + t*t*F*F/6 <= Q(".14")
    assert 1/(1 - Q(".14")/3) < Q("1.05")
    assert 1 + 2*(al + be*H) + 2*(la + m*(Q(1, 4) - l0)) + Q(1, 4) < 2
    assert MOMENT_L[0] == MOMENT_X[0] == 0 and MOMENT_L[-1] == Q(1, 4)
    assert all(v < w for v, w in zip(MOMENT_L, MOMENT_L[1:]))
    assert all(v < w for v, w in zip(MOMENT_X, MOMENT_X[1:]))
    for lo, hi in zip(MOMENT_L, MOMENT_L[1:]):
        for a1, a2 in zip(MOMENT_X, MOMENT_X[1:]):
            moment_cell(lo, hi, a1, a2)


def conversion():
    log2up = Q("0.693147180559946")
    assert 2*sum(Q(1, (2*i + 1)*3**(2*i + 1)) for i in range(20)) + Q(9, 4*3**41) < log2up
    return n*10**6/((n - 1)*log2up)


# A2 and A3. Scaled test and diagonal tensor entries.
k, B0 = Q(".28"), Q(".000000045")
j = g*g/(3*b)
gcost = -j*l0**3*(Q(2, r*r) - (1 + Q(1, r))**2/n + m*(Q(1, r) + Q(1, r*r) - (1 + Q(1, r))**2/n))
tex = j*(4*l0)**2
priceA, priceB = Q('.000106'), Q('.000108')
Tmax = priceA**2/(4*priceB)
cut = Q('.017')


@lru_cache(None)
def tensor_price(w):
    """Diagonal bound P_i in A2."""
    pr = Q(w, n)
    ll = pr*(1 - pr)
    ma = L + g*pr
    cr = 1 - 2*pr
    if not ll:
        return Q(0)
    best = Tmax
    for i in range(190, 250):
        left = Q(i, 1000)
        right = left + Q(1, 1000)
        radius = sqrt(1 - 4*left)
        Wmin = (L + g*(1 - radius)/2)**2
        assert L + g*(1 - radius)/2 > 0 and 0 < Wmin <= H*H
        eps = (Q(".32") if left < Q(".2") else k)*left/l0 - ((1 - 4*al)*radius + 4*be*H)**2/2
        assert eps > 0
        bmin = ll/(ll + right/r*ma**2/Wmin)
        bmax = ll/(ll + left/r*ma**2/(H*H))
        M = max(abs(cr*(b - Q(1, 2) + 2*al) + 2*be*ma) for b in (bmin, bmax))
        maxrho = min(1, (right/r + cut)/ll)
        gain = 2*cr**2*la**2*bmin**2/(1 + 2*maxrho*M*M/eps)
        best = min(best, gain)
    return Q(int(best*10**16), 10**16)


low_price = Q(".019")
low_break = Q(".195")
LS = [Q(i, 1000) for i in range(190, 200)] + [Q(i, 500) for i in range(100, 126)]
XS = list(map(Q, ("0", ".0001", ".0002", ".0003", ".0004", ".0005", ".0006", ".0007", ".0008", ".0009", ".001", ".0011", ".0012", ".0013", ".0014", ".0015", ".0016", ".002", ".0025", ".003", ".004",
                  ".005", ".006", ".008", ".01", ".013", ".017", ".022",
                  ".029", ".036", ".045", ".055", ".068", ".081", ".085")))


eta = Q(".342")
cut2 = Q(".004")
maxQ = Q(".17")
bonus = eta*maxQ/n**2


def state_cell(llo, lhi, dlo, dhi):
    # Coordinates (x,y,z,1).
    M, prod = new_form(4)
    x, y, z, one = ([Q(int(i == j)) for j in range(4)] for i in range(4))
    lo = llo/l0
    hi = lhi/l0
    lam = lhi/r
    R = lam + dhi
    u = lam
    umin = llo/r
    D = plus(sca(sqrt(R), z), sca(abs(c), y))
    T = plus(sca(al*sqrt(R), z), sca(abs(al*c + be), y))
    Tin = al + H*be
    # Terms from S and M
    prod(sg*lo - 2*lhi + 4*umin, x, x)
    prod(((-sg*hi*2*lam + 2*lam*min(0, 2*llo - 4*u))/L**2 + sg*lo*2*be*(1 - Q(2, n))/g), y, y)
    prod(-sg*hi*(1 + 2*al)/n, D, D)
    prod(-sg*hi*2*be/n, D, y)
    # Third moment of the column vectors
    Z = ((1 - 4*al)*sqrt(1 - 4*llo) + 4*be*H)**2
    kk = Q(".32") if llo < Q(".20") and dhi <= cut else k
    theta = kk*hi
    assert kk*lo > Z/2
    prod(-theta, x, x)
    # remaining M
    prod(-2*lam, D, D)
    prod(-4*max(lam, dhi), D, T)
    prod(-2*lam*sqrt(Z)/L**2, y, y)
    prod(-2, T, T)
    # G correction
    j = g*g/(3*b)
    bK = plus(sca(lam, D), sca(Q(1, 2), x), sca(lam/L, y))
    bF = plus(bK, sca(Q(2, n), D), sca(Q(4, n), T), sca(2*R + 2*u + 2*Tin, T))
    prod(-2*g/(3*b), y, bF)
    prod(-4*j, T, bK)
    prod(-j/n*(3*lhi + 2*u + 1), D, D)
    prod(-4*j/n*(2*lhi + u + 1), D, T)
    prod(-4*j/n, T, T)

    prod(-4*j*lam*lam/L**2, y, y)
    # Contribution of m*ell*B
    dplus = plus(D, sca(2, T))
    prod(-j*m*lhi*2*lam/(L**2), y, y)
    prod(-j*m*lhi/n, dplus, dplus)
    # Matching pairs
    B = plus(sca((lhi*lhi/r) + u*u, one), sca(dhi, x), sca(2*Tin, T))
    V = plus(
        sca(U*sqrt(R)/2, x),
        sca(U*lam/(2*L) + 2*h*be*sqrt(R), y),
        sca(U*al*sqrt(R), D),
        sca(t*h/(6*lo), B))
    prod(-Q("1.06")/(j0*b), V, V)

    M = [[M[max(i, j)][min(i, j)] for j in range(4)] for i in range(4)]
    M[2][2] += B2*lo**2
    M[3][3] += B0*lo**2
    if dhi > cut2:
        M[3][3] -= bonus*hi**2
    if dhi > cut:
        M[3][3] -= Tmax*hi**2
    for j in (1, 0):
        assert isinstance(M[j][j], Q) and M[j][j] > 0
        if j == 0:
            M[3][3] += Q(4, 5)*M[0][0]*dlo**2
            M[0][0] /= 5
        M = [[M[i][a0] - M[i][j]*M[a0][j]/M[j][j]
              for a0 in range(4)] for i in range(4)]
    # B4*z^4 >= B4*(2*s*z^2-s^2). Search only for a rational witness s.
    linear = M[2][3]
    quadratic = M[2][2]
    free = M[3][3]

    def cert(q):
        e = quadratic + 2*B4*(llo/l0)**2*q
        w = free - B4*(llo/l0)**2*q*q
        return e > 0 and w > 0 and e*w > linear**2

    minz = max(0, sqrt(1 - 4*lhi) - Q(1, 10**12) - abs(c))*(H + L)/2
    # Try the derivative test on the full half-line before a quartic tangent.
    C4 = B4*(llo/l0)**2
    if (minz and 2*C4*minz**3 + quadratic*minz + linear >= 0
        and quadratic + 6*C4*minz**2 >= 0
        and C4*minz**4 + quadratic*minz**2 + 2*linear*minz + free >= 0):
        return
    if cert(Q(0)):
        return
    lo, hi = Q(0), Q(10)
    for _ in range(64):
        q = (lo + hi)/2
        if cert(q):
            return
        e = quadratic + 2*B4*(llo/l0)**2*q
        if e <= 0 or e**2*q < linear**2:
            lo = q
        else:
            hi = q
    raise AssertionError((llo, lhi, dlo, dhi))


def verify_states():
    for l in (Q(0), LS[0]):
        unscaled = const + slope*(l - l0) - AA*(l - l0)**2 - B0_unscaled
        unscaled -= gamma*a**2*2*a/1024 + ksig*Tlin*(l0 - l)
        target = (const - gcost)*l/l0 - B0 + Tmax + tex*Tlin - low_price*(low_break - l) + bonus
        assert unscaled > target, (l, unscaled - target)
    assert 0 < gcost < const and tex > 0 and t*l0/LS[0] >= t
    assert j0 > 0 and low_price > 0 and low_break > LS[0] and priceB > 0
    assert all(0 <= tensor_price(w) <= Tmax for w in range(n + 1))
    assert Q(".2") in LS and cut in XS and cut2 in XS and XS[-1] == Q(".085")
    assert 0 < la - m*l0 and 0 < al < Q(1, 4)
    F = 1 + 2*(al + be*H) + Q(1, 4*r)
    chi = (la - m*l0)*max(1, U/(4*j0))
    assert 1 + 2*(al + be*H) + m/4 < F
    tmax = t*l0/LS[0]
    assert tmax*(F + chi) + tmax*tmax*F*F/6 <= Q(".165")
    assert 1/(1 - Q(".165")/3) < Q("1.06")
    assert 1 + 2*(al + be*H) + Q(1, 2*r) + Q(1, 4) < 2
    assert LS[0] == Q(".19") and XS[0] == 0 and LS[-1] == Q(1, 4)
    assert all(v < w for v, w in zip(LS, LS[1:]))
    assert all(v < w for v, w in zip(XS, XS[1:]))
    for lo, hi in zip(LS, LS[1:]):
        for a1, a2 in zip(XS, XS[1:]):
            state_cell(lo, hi, a1, a2)
    assert high_bound() > const/(4*l0) + Tmax + bonus + tex*Tlin
    return sum(row_price(w)*comb(n, w)*p**w*(1 - p)**(n - w) for w in range(n + 1)) * conversion()


def row_price(w):
    pr = Q(w, n)
    lr = pr*(1 - pr)
    G = (H + L)**2*(pr - p)**2
    price = (const - gcost)*lr/l0 - B0 - B2*G - B4*G*G
    price += tex*a*a*(3*fdown(pr) - 2*a)/1024
    price += tensor_price(w)
    price -= low_price*max(0, low_break - lr)
    row = t*t*b*price/2
    if w in (0, 1, n - 1, n):
        row -= 1
    return row


# B1 and B2. Central test and repeated tensor indices.
beta_c = Q(".069")
xi = Q("1.013")
unit = xi**2
tauq = m + (Q(1, r) - m)/xi
assert 1 <= xi and 0 < tauq <= Q(1, r)
scale = Q("1.25")
Mcap = Q(".015")
Kcap = Q(".52")


def row(i):
    """Repeated-index bound T_i in B2."""
    P = Q(i, n)
    lev = P*(1 - P)
    if not lev:
        return Q(0)
    m = L + g*P
    c1 = 1 - 2*P
    cc = c1**2
    chi = (1 - 4*al)*(c1 - c*m)
    M = min(Q(1), (Q(1, 4*r) + cut2)/lev)
    rep = min(cc, abs(c1)*Mcap/(M*m))
    vals = []
    for u in range(212, 250, 2):
        lo = Q(u, 1000)
        hi = lo + Q(".002")
        wlo = (L + g/2*(1 - sqrt(1 - 4*lo)))**2
        whi = (L + g/2*(1 + sqrt(1 - 4*lo)))**2 + g*g*(Q(1, 4) - lo)
        wlo = max(wlo, (L + g*((hi + Q(".24")**2/(H + L)**2 - p*p)/c))**2)
        assert L + g*((hi + Q(".24")**2/(H + L)**2 - p*p)/c) > 0
        bl = lev/(lev + hi*m*m/r/wlo)
        bh = lev/(lev + lo*m*m/r/whi)
        assert 0 < bl <= bh < 1
        a = 3*Q("1.75")
        m0 = cc*2*bl*bl + a*rep*min(bl*(1 - bl), bh*(1 - bh))
        m1 = Q(4)*bl*bl*cc + min(-2*c1*chi*bl, -2*c1*chi*bh) + a*rep*(1 - bh)*(1 + 2*bl)
        M1 = Q(4)*bh*bh*cc + max(-2*c1*chi*bl, -2*c1*chi*bh) + a*rep*(1 - bl)*(1 + 2*bh)
        m2 = Q(2)*bl*bl*cc + min(-2*c1*chi*bl, -2*c1*chi*bh) + a*rep*(1 - bh)*(1 + bl)
        eps = eta*scale*(lo/l0)**2 + M*min(0, m2)
        if eps <= 0:
            return Q(0)
        lower = m0 - M*max(m1*m1, M1*M1)/(4*eps)
        if lower <= 0:
            return Q(0)
        vals.append(la**2*lower)
    return min(Q(int(min(vals)*10**15), 10**15), tensor_price(i) + Q(".0000013"))


# Quadratic form before eliminating any variable.


def central_cell(llo, lhi, dlo, dhi):
    # Coordinates (x,y,z,1).
    M, prod = new_form(4)
    x, y, z, one = ([Q(int(i == j)) for j in range(4)] for i in range(4))
    lo = llo/l0
    hi = lhi/l0
    lam = lhi/r
    R = lam + dhi
    u = lhi*tauq
    umin = llo*tauq
    D = plus(sca(sqrt(R), z), sca(abs(c), y))
    T = plus(sca(al*sqrt(R), z), sca(abs(al*c + beta_c), y))
    Tin = al + H*beta_c
    # Terms from S and M
    prod(sg*lo/xi - 2*lhi + 4*umin, x, x)
    prod(((-sg*hi/xi*2*lam + 2*lam*min(0, 2*llo - 4*u))/L**2 + sg*lo/xi*2*beta_c*(1 - Q(2, n))/g), y, y)
    prod(-sg*hi/xi*(1 + 2*al)/n, D, D)
    prod(-sg*hi/xi*2*beta_c/n, D, y)
    # Third moment of the column vectors
    Z = ((1 - 4*al)*sqrt(1 - 4*llo) + 4*beta_c*H)**2
    assert 0 <= dlo < dhi <= cut2
    prod(-eta*scale*hi**2, x, x)
    prod(-4*(1 - 4*al)**2*dhi*dhi, z, z)
    prod(-2*abs((1 - 4*al)*c - 4*beta_c)*sqrt(R*Kcap), x, y)
    prod(-Q("10.5")*lam*Mcap*sqrt(1 - 4*llo)*sqrt(R)/L**2, y, one)
    # remaining M
    prod(-2*lam, D, D)
    prod(-4*(max(lam, dhi) + lam - u), D, T)
    prod(-2*lam*sqrt(Z)/L**2, y, y)
    prod(-2, T, T)
    # G correction
    j = g*g/(3*b)
    bK = plus(sca(lam, D), sca(sqrt(R*Kcap), x), sca(lam/L, y))
    bF = plus(bK, sca(Q(2, n), D), sca(Q(4, n), T), sca(2*R + 2*u + 2*Tin, T))
    prod(-2*g/(3*b), y, bF)
    prod(-4*j, T, bK)
    prod(-j/n*(3*lhi + 2*u + 1), D, D)
    prod(-4*j/n*(2*lhi + u + 1), D, T)
    prod(-4*j/n, T, T)

    prod(-4*j*lam*lam/L**2, y, y)
    # Contribution of m*ell*B
    dplus = plus(D, sca(2, T))
    prod(-j*m*lhi*2*lam/(L**2), y, y)
    prod(-j*m*lhi/n, dplus, dplus)
    # Matching pairs
    B = plus(sca((lhi*lhi/r) + u*u, one), sca(dhi, x), sca(2*Tin, T))
    V = plus(
        sca(U*sqrt(R)/2, x),
        sca(U*lam/(2*L) + 2*h*beta_c*sqrt(R), y),
        sca(U*al*sqrt(R), D),
        sca(U*(lam - u)/4, one), sca(t*xi*h/(6*lo), B))
    prod(-Q("1.06")/(j0*b), V, V)

    M = [[M[max(i, j)][min(i, j)] for j in range(4)] for i in range(4)]
    M[2][2] += B2/unit*lo**2
    M[3][3] += B0/unit*lo**2

    return M


ta = Q(1, r)
cost = conversion()*t*t*b/2
anchor = unit*l0**2*(sg/xi*(ta - m) + l0*(-2*ta + 4*ta*tauq - 2*tauq**2 +
    j*(2*ta*tauq - (1 + tauq)**2/n + m*(ta + tauq**2 - (1 + tauq)**2/n))))
change = cost*(anchor - const + gcost)


def zmin(l, h0):
    # Reverse triangle inequality with directed square roots.
    return (H + L)/2*max(0, sqrt(1 - 4*h0) - Q(1, 10**12) - abs(c), abs(c) - sqrt(1 - 4*l))


def fixed_checks():
    left = Q(".212")
    topZ = Q(".24")
    assert Q(1) + 2*(al + beta_c*H) + Q(2, 4*r) + Q(1, 4) < 2
    assert (p + topZ/(H + L))**2 <= Kcap
    assert eta*scale*(left/l0)**2 > (1 - 4*al)**2*topZ**2/2
    assert eta == Q(".342") and cut2 == Q(".004") and 0 < bonus
    tm = xi*t*l0/left
    chi = (la - m*l0)*max(1, U/(4*j0))
    F = 1 + 2*(al + beta_c*H) + Q(1, 4*r)
    assert tm >= t and tm*(F + chi) + tm**2*F**2/6 < Q('.165')
    assert t*(Q('.36')*F + chi) < Q('.14')
    assert h*(1/(1 - Q(".165")) - (1 - Q(".165"))) < 1

# B3. Central comparison and unconditional averaging.
W = range(n + 1)
Z = [((H + L)*(Q(i, n) - p))**2 for i in W]
mass = [Q(comb(n, i)*19**i*13**(n - i), 32**n) for i in W]
upper = Q("9.43075")
fixed = Q(".0009")
rate = Q(".10")
nu = Q(".03898")


def mean(v):
    return sum(mass[i]*v[i] for i in W)


def cells():
    assert change < 0 and unit == xi**2 and unit >= 1
    assert Q(".212") + 19*Q(".002") == Q(".25") and 8*Q(1, 2000) == cut2
    assert zmin(Q(".19"), Q(".212"))**2 > nu > 0
    assert Q(".24")**2 > nu
    for j in range(212, 250, 2):
        l = Q(j, 1000)
        h = l + Q(".002")
        lo = l/l0
        hi = h/l0
        for q in range(8):
            xl = Q(q, 2000)
            xh = xl + Q(1, 2000)
            M = central_cell(l, h, xl, xh)
            # B3.2 converts the row increment to effective units.
            assert fixed + change*hi > 0
            M[3][3] += (fixed + change*hi)*lo**2/(cost*unit)
            M[2][2] -= rate*hi**2/(cost*unit)
            d4 = B4*scale*lo**2
            for k in (1, 0):
                assert M[k][k] > 0
                if k == 0:
                    M[3][3] += Q(9, 10)*M[k][k]*xl**2
                    M[k][k] /= 10
                M = [[M[i][r] - M[k][i]*M[k][r]/M[k][k] for r in range(4)] for i in range(4)]
            b, e, f = M[2][2], M[2][3], M[3][3]
            # Nonnegative quartic on z>=z_min via monotonicity or tangent.
            u = zmin(l, h)
            if (d4*u**4 + b*u*u + 2*e*u + f >= 0 and 2*d4*u**3 + b*u + e >= 0 and 6*d4*u*u + b >= 0):
                continue
            for r in range(1001):
                s = Q(r, 10000)
                B = b + 2*d4*s
                if B > 0 and B*(f - d4*s*s) > e*e:
                    break
            else:
                raise AssertionError((l, xl, b, e, f))


def main():
    assert sum(mass) == 1 and mean(Z) == (H + L)**2*p*(1 - p)/n
    assert (len(MOMENT_L) - 1)*(len(MOMENT_X) - 1) == 140
    assert (len(LS) - 1)*(len(XS) - 1) == 1190
    verify_moments()
    print("PASS 140 unscaled rectangles", flush=True)
    baseline = verify_states()
    assert Q("7.991068637910") < baseline < Q("7.991068637911")
    print("PASS 1190 scaled rectangles", flush=True)
    fixed_checks()
    cells()
    print("PASS 152 central rectangles", flush=True)
    P = [tensor_price(i) for i in W]
    T = [row(i) for i in W]
    assert min(P) >= 0 and min(T) >= 0
    assert scale == Q("1.25") and B4 == Q(".004")
    inc = [min(cost*bonus, Q(".6")*(nu - Z[i]),
              cost*(unit*T[i] - P[i] - (unit*scale - 1)*B4*Z[i]**2) - fixed + rate*Z[i])
           for i in W]
    lower = baseline + mean(inc)
    assert Q("7.993888564338") <= lower < Q("7.993888564339")
    assert lower > Q("7.99388") and upper < Q("1.18")*Q("7.99388")
    print("PASS 129 weights, lower certificate in [7.993888564338, 7.993888564339) microbits")
    print("PASS 9.43075 / 7.99388 < 1.18")
    return lower


if __name__ == "__main__":
    if sys.argv[1:]:
        raise SystemExit("usage: python -IB verify.py")
    main()
