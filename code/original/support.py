#!/usr/bin/env python3
"""Evaluate a supporting point of the two-sided or one-sided arc formulas.

python3 code/support.py a b P1 P2 w1 w2
python3 code/support.py --examples
Use fractions or finite decimals. Weights are nonnegative with positive sum.
Every displayed interval is closed. R1,R2 are in bits per real channel use.
"""
import argparse
import platform
from fractions import Fraction as F
from region import (bits,domain,mac,optimal,reflect,scaled_bounds,weight,
                    EXAMPLE,Z1,Z2,Z3,Z4,z_condition,fixed_z,z_parameters,eligible)
from benchmarks import check,U


def solve(a,b,p,Q,w1,w2):
    a,b,p,Q,w1,w2=map(F,(a,b,p,Q,w1,w2))
    case=domain(a,b,p,Q)
    (x,y),swap,T=optimal(a,b,p,Q,w1,w2)
    print('Channel a',a,'b',b,'P1',p,'P2',Q,'case',case,'w1',w1,'w2',w2)
    if swap:
        a,b,p,Q=reflect((a,b,p,Q))
    if b==0:
        q,lin,sq=z_condition(a,p,Q)
        print('Z test at T=Q, q',q,'linear margin',lin,'squared margin',sq)
        print('Z fixed tau=5/2 sufficient',fixed_z(*z_parameters(a,p,Q,Q)))
    else:
        _,tau,h,s=next(eligible(a,b,p,Q))
        print('Two-sided comparison parameters tau',tau,'h',h,'s',s)
    r,s,j,k,rows=mac(a,b,p,Q,T)
    check((x,y)==((s,r) if swap else (r,s)))
    print('split user',1 if swap else 2,'private power',T,'common power',Q-T)
    print('Local ratios w_unsplit/w_split at T=0, T=Q, selected T',
          weight(a,b,p,F(0)),weight(a,b,p,Q),weight(a,b,p,T))
    print('public MI at unsplit, split receivers',bits(j),bits(k))
    print('private MI at unsplit, split receivers',bits(rows[0]),bits(rows[3]))
    print('conditional MAC intervals (private, public, joint), unsplit then split')
    print(*[bits(v) for v in rows])
    print('2^(2 R1)',x,'2^(2 R2)',y)
    print('R1',bits(x),'R2',bits(y),'sum',bits(x*y),'bits/real use')
    A,B=scaled_bounds(x),scaled_bounds(y)
    print('weighted support, exact rational endpoints',
          *[(w1*A[i]+w2*B[i])/U for i in range(2)])
    return x,y


def examples():
    print('Python',platform.python_version(),'standard library only, deterministic, no seed')
    print('The local ratios describe tangent slopes even for a corner solution.')
    for point,w1,w2 in (
        (EXAMPLE,14211953,336160),(reflect(EXAMPLE),336160,14211953),
        (EXAMPLE,1,1),(EXAMPLE,1,0),(Z1,11011,10200),(Z2,F(13,8),1),
        (reflect(Z2),1,F(13,8)),(Z2,65,16),(Z2,65,48),(Z2,1,1),(Z2,1,0),(Z3,44,19),(Z4,100,37),
        ((F(1,310),F(1,310),F(31,10),F(31,10)),500,1),
        ((F(1,3010),F(1,3010),F(301,100),F(301,100)),2000,1),
        ((F(1,64),F(1,64),F(8),F(8)),F(25,2),1)):
        print()
        solve(*point,w1,w2)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--examples',action='store_true')
    ap.add_argument('inputs',nargs='*',type=F,metavar='rational')
    args=ap.parse_args()
    if args.examples:
        if args.inputs:
            ap.error('Use --examples alone.')
        examples()
    elif len(args.inputs)==6:
        try:
            solve(*args.inputs)
        except (ValueError,ArithmeticError) as exc:
            ap.error('Check the channel domain and the two weights. '+str(exc))
    else:
        ap.error('Supply six arguments a b P1 P2 w1 w2 or use --examples.')


if __name__=='__main__':
    main()
