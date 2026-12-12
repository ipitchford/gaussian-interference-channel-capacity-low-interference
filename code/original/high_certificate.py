"""Exact arithmetic for the high-power entropy comparison. Python 3, stdlib.
Each table entry is an integer divided by 10,000. No optimization or seeds.
"""
from fractions import Fraction as F

TABLES = {
    24: [
        (0,     5000, 6014, 5000),
        (4270,  4070, 6870, 5464),
        (7880,  3100, 7014, 5786),
        (10000, 2420, 10000, None),
    ],
    23: [
        (0,     5000, 5581, 5000),
        (2430,  4505, 5707, 5289),
        (4730,  4001, 6566, 5165),
        (6395,  3506, 6728, 5441),
        (8255,  2947, 6901, 5861),
        (9520,  2569, 6901, 5808),
        (10000, 2410, 10000, None),
    ],
}

def check(den):
    G = F(1, den)
    half = F(1, 2)
    rows = [[F(a, 10000) if a is not None else None for a in row]
            for row in TABLES[den]]
    n = len(rows) - 1
    assert rows[0][0] == 0 and rows[0][1] == rows[0][3] == half
    assert rows[n][0] == rows[n][2] == 1 and G < rows[n][1] < half
    p = [G*y*y/t for y, t, x, b in rows]
    L, E = 1 - p[n], half + rows[n][1]
    assert half + G/2 < E - G/2 < E < L < 1
    intervals, charges = [], []
    for i in range(n):
        y, t, x, b = rows[i]
        Y, T, X, _ = rows[i+1]
        assert y < Y and t > T and 0 < x <= X
        h = t - T
        c = G*(Y-y)**2/h
        assert c*h == G*(Y-y)**2
        assert b >= t and (i == 0 or b > t)
        a = x if i == 0 else x + G*y*y/(b-t)
        assert a >= x and (a-x)*(b-t) == G*y*y
        assert half <= b <= L and half <= a <= L
        lo, hi = x-c-p[i+1], x-p[i]
        assert half <= lo < hi <= L
        intervals.append((lo, hi))
        charges += [(a, c), (b, h)]
    def tail(z):
        return (L-max(z, E)
                +sum(max(0, r-max(z, l)) for l, r in intervals)
                -sum(m for a, m in charges if a >= z))
    assert tail(half) == 0
    print("1/%d, %d steps: floor(10^6 * atom), floor(10^6 * closed upper tail)" %
          (den, n))
    for a in sorted(set(a for a, m in charges)):
        margin = tail(a)
        assert margin >= 0
        print(a*10**6//1, margin*10**6//1)

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O for the certificate checks.")
    for d in TABLES: check(d)
