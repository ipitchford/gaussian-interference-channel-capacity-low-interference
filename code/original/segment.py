#!/usr/bin/env python3
"""Gaussian superposition on the symmetric channel. No converse assumed.

From the bundle root: python3 code/segment.py --out data
Requires only the standard library and the companion benchmarks.py.
All rate quantities except display intervals use the exact factor 2**(2R).
"""
import argparse
import csv
import platform
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path

from benchmarks import check, check_point, corners, inside, interval, noisy, outer, vertices


def bits(v):
    return interval(v**6)  # benchmarks.interval takes 2**(12R)


def all_rows(g, P, q, c, private, first, second):
    # Message V_i is private. Message U_i is common. Layer rates are
    # arguments in exponential coordinates; the gains below are power gains.
    rates = {"V1":private, "V2":private, "U1":first, "U2":second}
    for receiver in (1,2):
        labels = ("V"+str(receiver), "U1", "U2")
        powers = (q, c if receiver==1 else g*c, g*c if receiver==1 else c)
        n = 1+g*q
        check(n+sum(powers)==1+(1+g)*P)
        for mask in range(1,8):
            subset = [labels[k] for k in range(3) if (mask>>k)&1]
            received = sum(powers[k] for k in range(3) if (mask>>k)&1)
            rhs = 1+received/n
            lhs = prod(rates[label] for label in subset)
            check(lhs<=rhs, g, P, receiver, subset, lhs, rhs)
            yield [receiver, "+".join(subset), received, n, lhs, rhs,
                   bits(lhs), bits(rhs), bits(rhs/lhs), int(lhs==rhs)]


def case(g,P,counts,ep_writer,mac_writer,grid_writer,covered):
    check(0<g<1 and P>0)
    q=(1-g)/(g*(1+g))
    c=P-q
    n=1+g*q
    d=n+q
    check(n==2/(1+g) and d==1/g)
    check(c>(1-g)/g**3, 'Distinct segment needs P-q>(1-g)/g^3.', g,P)
    # 2^(2A), 2^(2B), 2^(2T), 2^(2S).
    A=1+q/n
    B=1+g*c/d
    T=1+(1+g)*c/d
    S=A*A*T
    check(S==(1+(1+g)*P)*(1+g)**2/(4*g))
    direct=1+c/d
    check(T>direct>B>1 and B**2>T)
    check(A==d/n and 1<T/B<B<=direct)
    # Test the equality threshold at the same gain without asserting
    # a positive length there.
    c0=(1-g)/g**3
    check((1+g*c0/d)**2==1+(1+g)*c0/d)
    if g not in covered:
        covered.add(g)
        B0=1+g*c0/d
        T0=1+(1+g)*c0/d
        P0=q+c0
        check(A*A*T0==(1+(1+g)*P0)*(1+g)**2/(4*g))
        check(len(list(all_rows(g,P0,q,c0,A,B0,B0)))==14)
        print('Threshold g',g,'P0',P0,'private MI',bits(A),
              'public direct, cross, joint',bits(1+c0/d),bits(B0),bits(T0),
              'each rate',bits(A*B0),'sum',bits(A*A*T0))
    point=(g,g,P,P)
    # check_point also checks both corner decoding recipes, all clipped ETW
    # vertices, all power allocations in their witnesses, and TIN.
    grid_writer.writerow(check_point(point,counts))
    check(noisy(*point)=='no')
    bounds=outer(*point)
    vs=vertices(bounds)
    # ETW maximum sum at a vertex, in 2^(12R) coordinates.
    me=max(x*y for x,y in vs)
    check(S**6<=me<(4*S)**6)
    gap=interval(me/S**6)
    for x,y in corners(*point):
        check(x*y<=S)
    tin=1+P/(1+g*P)
    check(tin**2<=S)
    check(1+2*P<=S)   # equal-time orthogonal sum
    if (g,P)==(F(1,400),10**10):
        print('Target g',g,'P',P,'private power',q,'common power',c)
        print('A',bits(A),'B',bits(B),'T-B',bits(T/B),'T',bits(T))
        print('S',bits(S),'width in R1',bits(B*B/T),'ETW sum gap',gap)
        print('Endpoint',bits(A*B),bits(A*T/B),'and its exchange')
    for index,(t1,t2) in enumerate(((B,T/B),(T/B,B)),1):
        x,y=A*t1,A*t2
        check(x*y==S)
        check(inside(x**6,y**6,bounds))
        checks=list(all_rows(g,P,q,c,A,t1,t2))
        check(len(checks)==14)
        nactive=sum(row[-1] for row in checks)
        check(nactive==5)
        counts['mac_rows']+=len(checks)
        counts['active_mac_rows']+=nactive
        counts['endpoints']+=1
        for row in checks:
            mac_writer.writerow([g,P,index,*row])
        ep_writer.writerow([g,P,index,q,c,x,y,S,bits(A),bits(t1),bits(t2),
                            bits(x),bits(y),bits(S),bits(B*B/T),gap,bits(direct),bits(B),bits(T)])


def run():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=Path('.'))
    ap.add_argument('--point',type=F,nargs=2,action='append',default=[],
                    help='Additional symmetric g P pair, rational, strict threshold required')
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    points=[(F(1,h),F(10**k)) for h,k in product(
        (400,500,625,800,900,1000,1600,2000), (10,11,12,13))]
    for pt in args.point:
        if tuple(pt) not in points:
            points.append(tuple(pt))
    counts=Counter()
    print('Python',platform.python_version(),'standard library only, deterministic, no seed')
    def handle(name):
        return (args.out/('segment-'+name+'.csv')).open('w',encoding='utf-8',newline='')
    with handle('endpoints') as a, handle('mac') as b, handle('grid') as c:
        ep_writer,mac_writer,grid_writer=(csv.writer(h,lineterminator='\n') for h in (a,b,c))
        ep_writer.writerow(['g','P','endpoint','private_power','common_power',
            '2^(2R1)','2^(2R2)','2^(2S)','A','t1','t2','R1','R2','S',
            'R1_width','ETW_max_sum_minus_S','public_direct','public_cross','public_joint'])
        mac_writer.writerow(['g','P','endpoint','receiver','subset','subset_power','noise_power',
            '2^(2rate)','2^(2MI)','rate','MI','slack','active'])
        grid_writer.writerow(['a','b','P1','P2','regime','noisy','tin1','tin2','tin_sum',
            'right1','right2','top1','top2','outer_rows','packing','vertices'])
        covered=set()
        for g,P in points:
            case(g,P,counts,ep_writer,mac_writer,grid_writer,covered)
        print('Threshold tests',len(covered))
    print('Grid points',len(points))
    for key in sorted(counts):
        print(key,counts[key])
    print('PASS. Rational tests, outward interval widths <= 2e-15 bits per real use.')
    print('The sample establishes feasibility. No optimality test is implemented.')


if __name__=='__main__':
    run()
