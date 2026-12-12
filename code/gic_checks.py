"""Independent exact checks for the Gaussian interference channel paper.

Written from the statements in the manuscript, not from the original replay code.
Acceptance decisions use exact rational arithmetic (fractions.Fraction) or exact
symbolic algebra (sympy). Floating values are printed only as illustrations.

Run:  uv run --no-project --python 3.12 --with sympy --with mpmath python3 -I gic_checks.py
"""
from fractions import Fraction as F
import random
import sys

import sympy as sp
import mpmath as mp

FAIL = []


def check(cond, msg):
    if not cond:
        FAIL.append(msg)
        print("FAIL:", msg)


# ---------------------------------------------------------------------------
# 1. Theorem 1: hypotheses of Proposition 7 at actual channels, with the
#    parameter choices of the uniform proof (tau, h, S per row).
# ---------------------------------------------------------------------------
ROWS = [  # (Pmin, cap, tau, h, S) ; row 1 is handled separately with epsilon
    (F(4), F(1, 13), F(5, 2), F(9, 5), F(2)),
    (F(5), F(1, 10), F(7, 2), F(2), F(2)),
    (F(7), F(1, 8), F(26, 5), F(2), F(2)),
    (F(20), F(1, 6), F(16), F(2), F(2)),
    (F(150), F(1, 5), F(120), F(2), F(2)),
]


def prop7_ok(a, b, p, Q, T, tau, h, S):
    """Return list of failed hypotheses (empty if all hold) for Proposition 7."""
    bad = []
    u, v = b * p, a * T
    M0 = 1 + p + v
    t1, k = tau / M0, h / M0
    H = 1 + u
    J = H + T
    D = 1 - S * a * J
    if D <= 0:
        return ["D>0"]
    beta2 = F(35, 6) / (J * D)
    t2 = F(3, 5) * beta2
    x1 = 1 / (b * (1 + p + v))
    z1s = b * x1 * x1
    x2 = 1 / (a * (1 + T + u))
    z2s = a * x2 * x2
    eta1, eta2 = z1s / t1, z2s / t2
    L1, L2 = x1 - eta1, x2 - eta2
    d1 = z1s / k
    d2 = z2s / (beta2 - t2)
    t0 = t1 + k
    q = 1 / (1 + v)
    e1 = t1 + u * x1 / (1 + v)
    e2 = t2 + v * x2 / (1 + u)
    tests = {
        "a(1+u)<1": a * (1 + u) < 1,
        "t1>b x1 (admissible rx1)": t1 > b * x1,
        "t2>a x2 (admissible rx2)": t2 > a * x2,
        "v e1<1": v * e1 < 1,
        "u e2<1": u * e2 < 1,
        "0<k<t1": 0 < k < t1,
        "beta2>t2": beta2 > t2,
        "t0<=q": t0 <= q,
        "S>=e1": S >= e1,
        "S>=t1^2/(t1-k)": S >= t1 * t1 / (t1 - k),
        "vS<1": v * S < 1,
        "d1<=L1 (Lemma 2a)": d1 <= L1,
    }
    lam = (x2 - q) / (e1 - t1)
    m = max(beta2, e2)
    tests["lambda>0"] = lam > 0
    tests["u m<1"] = u * m < 1
    tests["L2>=S+eta2+d2"] = L2 >= S + eta2 + d2
    tests["lambda(L1-max(d1,m))>=m-t2"] = lam * (L1 - max(d1, m)) >= m - t2
    # 1+lambda must equal w(T) of (4)
    w = (1 + a * T) * (1 + p - a * (1 + b * p)) / (a * p * (1 + b * p + T))
    tests["1+lambda=w(T)"] = (1 + lam) == w
    for kname, ok in tests.items():
        if not ok:
            bad.append(kname)
    return bad


def sample_channels(Pmin, cap, rng, n):
    """Random rational channels in a row, biased towards the binding corners."""
    out = []
    for _ in range(n):
        p = Pmin + F(rng.choice([0, 0, 1, 7, 50, 400, 3000]), rng.choice([1, 3, 10]))
        Q = Pmin + F(rng.choice([0, 0, 1, 7, 50, 400, 3000]), rng.choice([1, 3, 10]))
        ca = cap * F(rng.choice([1, 1, 1, 9, 1, 1, 1, 2]), rng.choice([1, 1, 2, 10, 1000]))
        cb = cap * F(rng.choice([1, 1, 1, 9, 1, 1, 1, 2]), rng.choice([1, 1, 2, 10, 1000]))
        ca, cb = min(ca, cap), min(cb, cap)
        a, b = ca / Q, cb / p
        out.append((a, b, p, Q))
    return out


rng = random.Random(20261212)
n_pts = 0
for (Pmin, cap, tau, h, S) in ROWS:
    chans = [(cap / Pmin, cap / Pmin, Pmin, Pmin)] + sample_channels(Pmin, cap, rng, 400)
    for (a, b, p, Q) in chans:
        for frac in [F(0), F(1, 1000), F(1, 7), F(1, 2), F(5, 6), F(1)]:
            for (aa, bb, pp, QQ) in [(a, b, p, Q), (b, a, Q, p)]:  # both orientations
                T = frac * QQ
                bad = prop7_ok(aa, bb, pp, QQ, T, tau, h, S)
                n_pts += 1
                check(not bad, f"Thm1 row Pmin={Pmin}: {bad} at a={aa},b={bb},p={pp},Q={QQ},T={T}")
# row 1: Pmin = 3 + eps, cap = eps/10, tau = 2 + eps/2, h = 2, S = 3/eps
for eps in [F(1, 2), F(1, 3), F(1, 10), F(1, 100), F(1, 10**4)]:
    Pmin, cap, tau, h, S = 3 + eps, eps / 10, 2 + eps / 2, F(2), 3 / eps
    chans = [(cap / Pmin, cap / Pmin, Pmin, Pmin)] + sample_channels(Pmin, cap, rng, 150)
    for (a, b, p, Q) in chans:
        for frac in [F(0), F(1, 2), F(1)]:
            for (aa, bb, pp, QQ) in [(a, b, p, Q), (b, a, Q, p)]:
                T = frac * QQ
                # the paper sets eps = 10 max(aQ,bp) for a given channel; use the row eps
                bad = prop7_ok(aa, bb, pp, QQ, T, tau, h, S)
                n_pts += 1
                check(not bad, f"Thm1 row1 eps={eps}: {bad} at a={aa},b={bb},p={pp},Q={QQ},T={T}")
print(f"[Thm 1] Proposition 7 hypotheses checked exactly at {n_pts} (channel, split, orientation) points")

# Row 1 with the channel's own epsilon = 10 max(aQ,bp) (the statement's choice)
n1 = 0
for _ in range(300):
    c = F(rng.randint(1, 500), 10**4)  # c <= 1/20
    eps = 10 * c
    p = 3 + eps + F(rng.choice([0, 0, 1, 20, 900]), rng.choice([1, 7]))
    Q = 3 + eps + F(rng.choice([0, 0, 1, 20, 900]), rng.choice([1, 7]))
    a = c / Q
    b = c * F(rng.choice([1, 1, 1, 1, 3]), rng.choice([1, 2, 5, 10])) / p
    b = min(b, c / p)
    for frac in [F(0), F(1, 3), F(1)]:
        for (aa, bb, pp, QQ) in [(a, b, p, Q), (b, a, Q, p)]:
            bad = prop7_ok(aa, bb, pp, QQ, frac * QQ, 2 + eps / 2, F(2), 3 / eps)
            n1 += 1
            check(not bad, f"Thm1 row1 own-eps: {bad}")
print(f"[Thm 1] row 1 with channel-specific epsilon: {n1} points")


# Uniform scalar tests of Section 5 (the actual proof), exact for the five fixed rows
def uniform_tests(Pmin, c, tau, h, S):
    j = (1 + c) / (Pmin + 1 + c)
    r = c * (1 + c) / Pmin
    D0 = 1 - S * (c + r)
    B0 = F(35, 6) / (1 - S * r)
    J0 = (c + r) / (1 - r)
    A0 = 7 * r / (3 * D0 * (1 - r))
    L0 = (1 - j) * (1 - 1 / tau) * (1 + 1 / c)
    S0 = (1 - j) * (1 - 1 / tau - 1 / h) * (1 + 1 / c)
    t = [tau > h > 0, tau > 1, (tau + h) * j <= 1, tau * tau <= S * (tau - h) * (1 + Pmin),
         S * (c + r) < F(1, 2), B0 < 1 + 1 / c, 3 * B0 / 5 + 1 < 1 + 1 / c,
         L0 > max(B0 + A0, 3 * B0 / 5 + 1 + J0), S0 > max(A0, J0)]
    return all(t), (L0, max(B0 + A0, 3 * B0 / 5 + 1 + J0), S0, max(A0, J0))


for (Pmin, cap, tau, h, S) in ROWS:
    ok, vals = uniform_tests(Pmin, cap, tau, h, S)
    check(ok, f"uniform tests row {Pmin}")
    print(f"[Thm 1] uniform row Pmin={Pmin}: ok={ok}; L0={float(vals[0]):.4f} > {float(vals[1]):.4f}; "
          f"S0={float(vals[2]):.4f} > {float(vals[3]):.4f}")
# row 1 symbolic in eps: check the uniform tests on a fine rational grid of eps in (0,1/2]
cnt = 0
for N in range(1, 2001):
    eps = F(N, 4000)
    ok, _ = uniform_tests(3 + eps, eps / 10, 2 + eps / 2, F(2), 3 / eps)
    cnt += 1
    check(ok, f"uniform row1 eps={eps}")
print(f"[Thm 1] uniform row-1 tests at {cnt} rational eps values in (0,1/2]")

# Example after Theorem 1
mp.mp.dps = 40
Cb = lambda t: mp.log(1 + t, 2) / 2
a = b = mp.mpf(1) / 3010
p = Q = mp.mpf('3.01')
T = mp.mpf('1.505')
r1 = Cb(p / (1 + a * T))
r2 = Cb(T / (1 + b * p)) + Cb(a * (Q - T) / (1 + p + a * T))
print(f"[Thm 1] example boundary pair: ({mp.nstr(r1, 10)}, {mp.nstr(r2, 10)})")
check(abs(r1 - mp.mpf('1.001530')) < 5e-7 and abs(r2 - mp.mpf('0.662062')) < 5e-7, "Thm1 example")

# ---------------------------------------------------------------------------
# 2. Theorem 2: elimination of tau, i.e. (22), and the Z example
# ---------------------------------------------------------------------------
def tau_exists(R, X, grid):
    for tau in grid:
        if R >= tau + tau / (tau - 1) and X >= tau + tau / (tau - 2) and X - R >= tau - 1:
            return True
    return False


grid = [2 + F(i, 400) for i in range(1, 4001)]  # tau in (2, 12]
mism = 0
ntest = 0
for _ in range(1500):
    a = F(rng.randint(1, 99), 100)
    v = F(rng.randint(0, 400), 10)
    k = (a + v) / (1 - a)
    thr = 1 + max(k, (1 + k) ** 0.5 + (1 + k) ** -0.5)  # float threshold for p/(1+v)
    for delta in [-0.02, 0.02]:
        ratio = F(thr * (1 + delta)).limit_denominator(10**6)
        p = ratio * (1 + v)
        m = 1 + p + v
        R, X = m / (1 + v), m / (a + v)
        if X - R < 0:
            continue
        ntest += 1
        if tau_exists(R, X, grid) != (delta > 0):
            # a grid can miss a narrow feasible window above threshold only when tau* > 12
            mism += 1
print(f"[Thm 2] (22) vs direct tau grid: {ntest} points at +-2% of the threshold, mismatches={mism}")
check(mism == 0, "(22) mismatch")

a, p, Q, T = mp.mpf(1) / 5, mp.mpf(800), mp.mpf(100), mp.mpf(50)
r1 = Cb(p / (1 + a * T))
r2 = Cb(T) + Cb(a * (Q - T) / (1 + p + a * T))
print(f"[Thm 2] Z example rates: ({mp.nstr(r1, 10)}, {mp.nstr(r2, 10)})")
check(abs(r1 - mp.mpf('3.102063')) < 5e-7 and abs(r2 - mp.mpf('2.845053')) < 5e-7, "Z example")
# test (3) at the example
aF, pF, QF = F(1, 5), F(800), F(100)
R = (1 + pF + aF * QF) / (1 + aF * QF)
X = (1 + pF + aF * QF) / (aF + aF * QF)
check(R >= F(25, 6) and X >= F(15, 2) and X - R >= F(3, 2), "test (3) at Z example")

# corner threshold (23) for small a tends to 3; for a=1/2
for aa in [F(1, 100), F(1, 2), F(9, 10)]:
    thr = max(1 / (1 - aa), 1 + (1 - aa) ** 0.5 + (1 - aa) ** -0.5)
    print(f"[Cor 3] corner threshold (23) at a={aa}: p >= {thr:.4f}")

# ---------------------------------------------------------------------------
# 3. Theorem 9: the six-step table, equal mass and the twelve tail floors
# ---------------------------------------------------------------------------
gam = F(1, 23)
TAB = [(0, 5000, 5581, 5000), (2430, 4505, 5707, 5289), (4730, 4001, 6566, 5165),
       (6395, 3506, 6728, 5441), (8255, 2947, 6901, 5861), (9520, 2569, 6901, 5808),
       (10000, 2410, 10000, None)]
y = [F(r[0], 10**4) for r in TAB]
t = [F(r[1], 10**4) for r in TAB]
x = [F(r[2], 10**4) for r in TAB]
be = [F(r[3], 10**4) if r[3] is not None else None for r in TAB]
m = 6
pp = [gam * y[i] ** 2 / t[i] for i in range(m + 1)]
L = 1 - pp[m]
E = F(1, 2) + t[m]
hh = [t[i] - t[i + 1] for i in range(m)]
cc = [gam * (y[i + 1] - y[i]) ** 2 / hh[i] for i in range(m)]
al = [x[0]] + [x[i] + gam * y[i] ** 2 / (be[i] - t[i]) for i in range(1, m)]
ll = [x[i] - cc[i] - pp[i + 1] for i in range(m)]
rr = [x[i] - pp[i] for i in range(m)]
check(t[0] == F(1, 2) and y[0] == 0 and y[m] == 1 and x[m] == 1, "table endpoints")
check(all(h > 0 for h in hh) and all(c > 0 for c in cc), "h_i,c_i>0")
check(all(F(1, 2) <= al[i] <= L and F(1, 2) <= be[i] <= L for i in range(m)), "alpha,beta in [1/2,L]")
check(L < 1, "L<1")
check(all(F(1, 2) <= ll[i] < rr[i] <= L for i in range(m)), "1/2<=l_i<r_i<=L")
check(all(be[i] > t[i] for i in range(1, m)), "beta_i>t_i for i>0 (needed for M_i<=F_i; M_0 is diagonal)")
check(all(x[i + 1] >= x[i] - cc[i] for i in range(m)), "x_{i+1}>=x_i-c_i (direction of step)")
for gg in [gam, F(1, 100), F(1, 10**4)]:
    q = (1 + gg) / 2
    e = 1 - q + t[m]
    check(q < e <= E < L, f"q<e<=E<L at g={gg}")
    check(t[m] > gg, "t_m>g")
    v = (1 - gg) / (1 + gg)
    check(v * e < 1, "v e<1")
# PSD of H_i and M_i <= F_i at the endpoint gain (det tests use gamma >= g)
for i in range(m):
    check(cc[i] * hh[i] - gam * (y[i + 1] - y[i]) ** 2 >= 0, "H_i psd")
    if i > 0:
        check((al[i] - x[i]) * (be[i] - t[i]) - gam * y[i] ** 2 >= 0, "M_i<=F_i")
    check((x[i] - cc[i]) * (t[i] - hh[i]) - gam * y[i + 1] ** 2 > 0, "M_i-H_i positive definite")
pos_mass = (L - E) + sum(rr[i] - ll[i] for i in range(m))
neg_mass = sum(cc) + sum(hh)
check(pos_mass == neg_mass, "equal mass")
charges = sorted([(al[i], 'a', cc[i]) for i in range(m)] + [(be[i], 'b', hh[i]) for i in range(m)])


def W(z):
    s = max(L - max(z, E), 0) + sum(max(rr[i] - max(z, ll[i]), 0) for i in range(m))
    s -= sum(cc[i] for i in range(m) if al[i] >= z)
    s -= sum(hh[i] for i in range(m) if be[i] >= z)
    return s


floors = [int((W(z) * 10**6) // 1) for (z, _, _) in charges]
print(f"[Thm 9] tail floors x1e6 at the 12 charges: {floors}")
check(floors == [0, 4680, 6389, 3374, 4528, 4093, 4827, 4471, 2627, 3286, 3110, 1535], "tail floors")
check(all(W(z) >= 0 for (z, _, _) in charges), "tails nonnegative")
# Section 8 claim: W bounded away from zero on compact subsets of (1/2, 81/100)
zs = sorted(set([z for (z, _, _) in charges] + ll + rr + [E, L, F(81, 100)]))
inner = [z for z in zs if F(1, 2) < z <= F(81, 100)]
check(all(W(z) > 0 for z in inner) and W(F(1, 2) + F(1, 10**9)) > 0, "W>0 on (1/2,81/100]")
check(min(al + be[:m]) == F(1, 2), "first charge at 1/2")
print(f"[Thm 9] equal mass {pos_mass}; min W on (1/2,0.81] breakpoints = {float(min(W(z) for z in inner)):.6f}")
check(16 * gam < (1 + gam) ** 4, "16g<(1+g)^4 at 1/23")

# ---------------------------------------------------------------------------
# 4. Theorems 4 and 5: symbolic identities
# ---------------------------------------------------------------------------
g, P, c, bt = sp.symbols('g P c beta', positive=True)
v = (1 - g) / (1 + g)
qs = v / g
P0 = (1 - g ** 3) / (g ** 3 * (1 + g))
check(sp.simplify(qs + (1 - g) / g ** 3 - P0) == 0, "P0 two forms")
check(sp.simplify(1 + (1 + g) * qs - 1 / g) == 0, "1+(1+g)q*=1/g")
K = (1 + g) ** 2 / (4 * g)
# 2^{2(2A*+T*)} identity
lhs = ((1 / g) / (1 + v)) ** 2 * (1 + g * (1 + g) * c)
rhs = (1 + (1 + g) * (qs + c)) * K
check(sp.simplify(lhs - rhs) == 0, "achievability identity")
# public MAC feasibility 2B*>=T* <=> c>=(1-g)/g^3 for c>0
expr = sp.factor((1 + g ** 2 * c) ** 2 - (1 + g * (1 + g) * c))
print("[Thm 4] (1+g^2c)^2-(1+g(1+g)c) =", expr)
check(sp.expand(expr - c * g * (c * g ** 3 + g - 1)) == 0, "MAC factor: sign of c g^3+g-1, i.e. c>=(1-g)/g^3")
# equality-set factorisation in Theorem 5
check(sp.expand((1 + qs + g * P) ** 2 - (1 + (1 + g) * P) / g - g ** 2 * (P - qs) * (P - P0)) == 0 or
      sp.simplify((1 + qs + g * P) ** 2 - (1 + (1 + g) * P) / g - g ** 2 * (P - qs) * (P - P0)) == 0,
      "Thm5 factorisation")
# (6): 1+g(1+g)c <= (1+gc beta)^2  <=> c >= (1+g-2beta)/(g beta^2), with beta=g/(1-5g)
b5 = g / (1 - 5 * g)
six = qs + ((1 + g) * (1 - 5 * g) ** 2 - 2 * g * (1 - 5 * g)) / g ** 3
check(sp.simplify(qs + (1 + g - 2 * b5) / (g * b5 ** 2) - six) == 0, "(6) form")
lim = sp.limit(g ** 3 * six, g, 0)
print(f"[Thm 5] g^3 * (6) -> {lim};  g^3*P0 -> {sp.limit(g**3*P0, g, 0)}")
check(lim == 1, "leading constant")
print(f"[Thm 5] at g=1/23: (6) gives P >= {float(six.subs(g, sp.Rational(1, 23))):.1f}, "
      f"P0 = {float(P0.subs(g, sp.Rational(1, 23))):.1f}")
# extension bound: (1+gc beta)/(1+g^2 c) <= beta/g

# Theorem 4 examples
mp.mp.dps = 50
for (gg, PP, want) in [(mp.mpf(1) / 23, mp.mpf(12000), ('4.074196', '4.055117')),
                       (mp.mpf(1) / 400, mp.mpf(10) ** 10, ('11.789525', '8.147447'))]:
    vv = (1 - gg) / (1 + gg)
    q = vv / gg
    cc_ = PP - q
    As = Cb(q / (1 + vv))
    Bs = Cb(gg ** 2 * cc_)
    Ts = Cb(gg * (1 + gg) * cc_)
    S5 = Cb((1 + gg) * PP) + mp.log((1 + gg) ** 2 / (4 * gg), 2) / 2
    print(f"[Thm 4] g={mp.nstr(gg,6)} P={mp.nstr(PP,6)}: sum={mp.nstr(S5, 18)} endpoint=({mp.nstr(As+Bs, 9)}, {mp.nstr(As+Ts-Bs, 9)})")
    check(abs(2 * As + Ts - S5) < mp.mpf(10) ** -40, "sum attained")
    check(abs(As + Bs - mp.mpf(want[0])) < 5e-7 and abs(As + Ts - Bs - mp.mpf(want[1])) < 5e-7, "Thm4 example")

# ---------------------------------------------------------------------------
# 5. Extension: unequal powers (Corollary 10 in the revised paper)
#    Outer:  R1+R2 <= (1/2)[C(p+gQ)+C(Q+gp)] + (1/2)log2 K   (all powers)
#    Inner:  for min(p,Q)>=q*, max(p,Q)>=P0: 2A*+C(g c_min + g^2 c_max)
#    Gap  =  (1/4) log2[(1+g c_max+g^2 c_min)/(1+g c_min+g^2 c_max)]
# ---------------------------------------------------------------------------
c1, c2 = sp.symbols('c1 c2', nonnegative=True)
X1 = 1 + g * c1 + g ** 2 * c2
X2 = 1 + g * c2 + g ** 2 * c1
# 1+p+gQ = X1/g with p=q*+c1, Q=q*+c2
check(sp.simplify(1 + (qs + c1) + g * (qs + c2) - X1 / g) == 0, "output power identity")
# 2^{4A*} = K/g
check(sp.simplify(((1 / g) / (1 + v)) ** 2 - K / g) == 0, "2^{4A*}=K/g")
# public feasibility at receiver 2 (sum C(g c2+g^2 c1)) given individual caps C(g^2 c1), C(g^2 c2):
feas = sp.expand((1 + g ** 2 * c1) * (1 + g ** 2 * c2) - X2)
print("[Ext] (1+g^2c1)(1+g^2c2)-(1+gc2+g^2c1) =", sp.factor(feas))
check(sp.expand(feas - c2 * g * (c1 * g ** 3 + g - 1)) == 0, "feasibility factor: c_max>=(1-g)/g^3")
# numeric illustration of the gap with exact rationals inside mpmath
for (gg, pq) in [(mp.mpf(1) / 23, (12000, 20000)), (mp.mpf(1) / 23, (12000, 12100)), (mp.mpf(1) / 100, (10 ** 6, 2 * 10 ** 6))]:
    vv = (1 - gg) / (1 + gg)
    q = vv / gg
    pmax, pmin = max(pq), min(pq)
    cmax, cmin = pmax - q, pmin - q
    outer = (Cb(pmax + gg * pmin) + Cb(pmin + gg * pmax)) / 2 + mp.log((1 + gg) ** 2 / (4 * gg), 2) / 2
    As = Cb(q / (1 + vv))
    inner = 2 * As + Cb(gg * cmin + gg ** 2 * cmax)
    gap = mp.log((1 + gg * cmax + gg ** 2 * cmin) / (1 + gg * cmin + gg ** 2 * cmax), 2) / 4
    print(f"[Ext] g={mp.nstr(gg,5)} powers={pq}: outer={mp.nstr(outer,10)} inner={mp.nstr(inner,10)} gap={mp.nstr(gap,6)}")
    check(abs(outer - inner - gap) < mp.mpf(10) ** -30, "gap formula")

print()
print("ALL CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILURES")
sys.exit(1 if FAIL else 0)
