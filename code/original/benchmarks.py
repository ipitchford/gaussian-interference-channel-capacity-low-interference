#!/usr/bin/env python3
"""Classical two-user real Gaussian interference benchmarks. Standard library only.

Run: python3 benchmarks.py --csv data/grid.csv [--point a b P1 P2 ...].
Use --point repeatedly for additional positive rational points. All rates are
bits per real use. See BENCHMARKS.md for proofs and interpretation.
"""
import argparse
import csv
import platform
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path


def check(ok, *details):
    if not ok:
        raise ArithmeticError(details)


# Integer intervals, scaled by M. Reduce to 1 <= x <= 2 and take 40 terms
# of 2 atanh((x-1)/(x+1)). The remaining terms are positive.
M = 10**32
D = 15
U = 10**D


def up(i, j):
    return -(-i // j)


def log12(x):
    check(1 <= x <= 2, x)
    z = (x-1) / (x+1)
    a, b = M*z.numerator // z.denominator, up(M*z.numerator, z.denominator)
    l, h, s, t = a, b, 0, 0
    for j in range(1, 81, 2):
        s += 2*l // j
        t += up(2*h, j)
        l, h = l*a*a // (M*M), up(h*b*b, M*M)
    return s, t + up(18*M, 8*81*3**81)


LOG2_LO, LOG2_HI = log12(F(2))


def fixed(v):
    return f"{v//U}.{v%U:0{D}d}"


@lru_cache(maxsize=50000)
def interval(q):
    """q=2**(12*r), return an enclosure of r with width <= 2*10**(-D)."""
    check(q >= 1, q)
    k = q.numerator.bit_length() - q.denominator.bit_length()
    if q < 2**k:
        k -= 1
    x = F(q, 2**k)
    l, h = log12(x)
    low = (k*LOG2_HI + l)*U // (12*LOG2_HI)
    high = up((k*LOG2_LO+h)*U, 12*LOG2_LO)
    check(0 <= high-low <= 2, q, low, high)
    return "[" + fixed(low) + "," + fixed(high) + "]"


# Each row (c,d,v) denotes c*R1+d*R2 <= log2(v)/2.
def outer(a, b, p, q):
    if a < 1 <= b:
        return [(d,c,v) for c,d,v in outer(b,a,q,p)]
    i, j = a*q, b*p
    rows = [(1,0,1+p), (0,1,1+q)]
    if a >= 1 and b >= 1:
        return rows + [(1,1,1+p+i), (1,1,1+q+j)]
    f, g = 1+i+p/(1+j), 1+j+q/(1+i)
    rows += [(1,1,(1+p)*(1+q/(1+j)))]
    if a >= 1:
        return rows + [(1,1,1+p+i), (1,2,(1+q+j)*f*(1+q/(1+i)))]
    return rows + [(1,1,(1+q)*(1+p/(1+i))), (1,1,f*g),
                   (2,1,(1+p+i)*g*(1+p)/(1+j)),
                   (1,2,(1+q+j)*f*(1+q)/(1+i))]


def inside(x, y, rows):
    """x=2**(12*R1), y=2**(12*R2), clearing all vertex denominators."""
    return x >= 1 and y >= 1 and all(x**c*y**d <= v**6 for c,d,v in rows)


def vertices(rows):
    vs = set()
    axes = [(-1,0,F(1)), (0,-1,F(1))]
    for (c,d,v), (e,f,w) in combinations(rows+axes, 2):
        det = c*f-d*e
        if det:
            check(6 % det == 0)
            k = 6 // det
            x = v**(f*k)*w**(-d*k)
            y = v**(-e*k)*w**(c*k)
            if inside(x,y,rows):
                vs.add((x,y))
    check(len(vs) >= 3, rows)
    return sorted(vs)


def packing(a,b,p,q,u,v):
    """Private powers (u,v). Entries are 2**(12*I) for the four bounds
    A,D,E,G at each receiver, where I is a conditional Gaussian MI.
    """
    def rx(alpha, own, other, ownpriv, otherpriv):
        n = 1+alpha*otherpriv
        return tuple((1+t/n)**6 for t in (
            ownpriv, own, ownpriv+alpha*(other-otherpriv),
            own+alpha*(other-otherpriv)))
    return rx(a,p,q,u,v)+rx(b,q,p,v,u)


def witness(x,y,caps):
    """Find common rates in exponential coordinates by intersecting intervals."""
    A,D1,E,G,B,D2,H,J = caps
    if x > D1 or y > D2:
        return None
    lo1, hi1 = max(F(1),x/A), min(x,J/y)
    lo2, hi2 = max(F(1),y/B), min(y,G/x)
    # y/H <= common2/common1 <= E/x.
    z = max(lo1,lo2*x/E)
    w = max(lo2,z*y/H)
    if not (lo1 <= z <= hi1 and lo2 <= w <= hi2 and y/H <= w/z <= E/x):
        return None
    check(1 <= z <= x and 1 <= w <= y)
    check(x/z <= A and x <= D1 and x*w/z <= E and x*w <= G)
    check(y/w <= B and y <= D2 and y*z/w <= H and y*z <= J)
    return z,w


def noisy(a,b,p,q):
    # sqrt(s)+sqrt(t) <= 1 iff r=1-s-t >= 0 and r^2 >= 4st.
    s, t = a*(1+b*p)**2, b*(1+a*q)**2
    r = 1-s-t
    if r < 0 or r*r < 4*s*t:
        return "no"
    return "equality" if r*r == 4*s*t else "strict"


def corners(a,b,p,q):
    def second_full(a,b,p,q):
        if b <= 1:
            # Polyanskiy--Wu (33) at R2=C2, delta'=0, second branch.
            A = (p+(1+q)/b)/(1+q)
            pw = A*((1+q)*b-b)/q
            check(pw == 1+b*p/(1+q))
            return pw
        # Receiver two can decode both. With the first link also
        # strong impose both MAC constraints. Otherwise user 1 treats
        # user 2 as noise. The residual MAC limit at receiver 2 may bind.
        cap1 = 1+p if a >= 1 else 1+p/(1+a*q)
        return min(cap1,(1+q+b*p)/(1+q),(1+p+a*q)/(1+q) if a>=1 else 1+p)
    return [(1+p,second_full(b,a,q,p)), (second_full(a,b,p,q),1+q)]


def check_point(point,counts):
    a,b,p,q = point
    check(min(point)>0)
    kind = 'weak' if max(a,b)<1 else ('strong' if min(a,b)>=1 else 'mixed')
    counts[kind] += 1
    rows = outer(*point)
    vs = vertices(rows)
    counts['vertices'] += len(vs)
    i,j = a*q,b*p
    tin1,tin2 = 1+p/(1+i), 1+q/(1+j)
    check(inside(tin1**6,tin2**6,rows))
    n = noisy(*point)
    counts['noisy_'+n] += 1
    if n != 'no':
        check(kind == 'weak')
        # TIN matches the noisy sum product of total/noise variances.
        target = (1+p+i)*(1+q+j)/((1+i)*(1+j))
        check(tin1*tin2 == target)
    if kind == 'strong':
        mac = [(1,0,min(1+p,1+j)),(0,1,min(1+q,1+i)),
               (1,1,min(1+p+i,1+q+j))]
        check(vs == vertices(mac))
    cs = corners(*point)
    for x,y in cs:
        check(inside(x**6,y**6,rows))
        if n != 'no':
            check(x*y<=target)
        # Check against independent MAC + noise decoding choices.
        ok = False
        for dec1,dec2 in product((False,True),repeat=2):
            at1 = (x<=1+p and y<=1+i and x*y<=1+p+i) if dec1 else x<=tin1
            at2 = (y<=1+q and x<=1+j and x*y<=1+q+j) if dec2 else y<=tin2
            ok |= at1 and at2
        check(ok,point,x,y)
    u = min(p,1/b) if b<1 else F(0)
    v = min(q,1/a) if a<1 else F(0)
    splits = list(dict.fromkeys([(u,v),(p,v),(u,q),(p,q)]))
    m = [packing(*point,*s) for s in splits]
    results = []
    for ox,oy in vs:
        # Strong channel tested at zero loss.
        factor = 1 if kind=='strong' else 2**6
        x,y = max(F(1),ox/factor),max(F(1),oy/factor)
        for k,caps in enumerate(m):
            zw = witness(x,y,caps)
            if zw is not None:
                break
        else:
            raise ArithmeticError((point,ox,oy))
        counts['merged' if k else 'base'] += 1
        z,w = zw
        priv1,priv2 = splits[k]
        check(priv1 < p or z==1)
        check(priv2 < q or w==1)
        check(priv1 > 0 or z==x)
        check(priv2 > 0 or w==y)
        results.append(' '.join([interval(ox),interval(oy),interval(x),interval(y),
                                 str(k),interval(z),interval(w)]))
    return [*map(str,point),kind,n,interval(tin1**6),interval(tin2**6),
            interval((tin1*tin2)**6),
            *(interval(t**6) for xy in cs for t in xy),
            ' | '.join(f'{c} {d} {interval(v**6)}' for c,d,v in rows),
            ' | '.join(f'{u} {v} ' + ' '.join(map(interval,row))
                       for (u,v),row in zip(splits,m)),
            ' | '.join(results)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--point', nargs=4, action='append', type=F, default=[])
    ap.add_argument('--csv',type=Path,default=Path('grid.csv'))
    args=ap.parse_args()
    gains = list(map(F,['1/100','1/16','1/4','1/2','9/10','1','2','20']))
    powers = list(map(F,['1/2','2','16','100']))
    points = list(product(gains,gains,powers,powers))
    extra = [tuple(map(F,line.split())) for line in (
        '3/8 3/8 8 8', '1/2 1/2 5 9', '1/2 1/2 9 5', '1/16 1/16 16 16',
        '1/4 1/4 100 100', '1/2 1/2 100 100', '1/4 1/4 16 16')]
    for point in extra + args.point:
        if tuple(point) not in points:
            points.append(tuple(point))
    counts = Counter()
    args.csv.parent.mkdir(exist_ok=True,parents=True)
    with args.csv.open('w',encoding='utf-8',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(['a','b','P1','P2','regime','noisy','tin1','tin2','tin_sum',
                         'right1','right2','top1','top2','outer_rows','packing','vertices'])
        for point in points:
            writer.writerow(check_point(point,counts))
    print('Python',platform.python_version(),'standard library only, deterministic, no seed')
    print('Grid points',len(points))
    for key in sorted(counts):
        print(key,counts[key])
    print('PASS. All decisions exact. Intervals have width <= 2e-15 bits per real use.')


if __name__ == '__main__':
    main()
