#!/usr/bin/env python3
"""Independent interval and witness audit of benchmarks.py's grid.csv.

Uses Decimal at 70 significant figures as a numerical transcription check.
The rigorous enclosures and feasibility checks are in benchmarks.py.
"""
import csv
import platform
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

getcontext().prec = 70
TOL = D('1e-52')
ZERO = D(0)
HALF = D('0.5')
LN2 = D(2).ln()
N = 0


def check(ok, *args):
    if not ok:
        raise ArithmeticError(args)


def number(s):
    x = Fraction(s)
    return D(x.numerator)/D(x.denominator)


@lru_cache(maxsize=30000)
def C(x):
    return (x+1).ln()/(2*LN2)


def confirm(pair,r):
    global N
    lo,hi = map(D,pair[1:-1].split(','))
    check(lo - TOL <= r <= hi + TOL and 0 <= hi-lo <= D('2e-15'), pair,r)
    N += 1


def verify(row):
    a,b,p,q = (number(row[k]) for k in ('a','b','P1','P2'))
    i,j = a*q,b*p
    strong = a >= 1 and b >= 1
    t1,t2 = C(p/(1+i)),C(q/(1+j))
    noisy = a.sqrt()*(1+j)+b.sqrt()*(1+i)
    check(row['noisy'] == ('strict' if noisy<1-TOL else 'no' if noisy>1+TOL else 'equality'))
    for key,ref in zip(('tin1','tin2','tin_sum'),(t1,t2,t1+t2)):
        confirm(row[key],ref)

    def companion(p,q,i,j):
        if j < p:
            return C(j/(1+q))
        other = C(p/(1+i)) if i < q else min(C(p),C(p+i)-C(q))
        return min(C(q+j)-C(q),other)
    for key,ref in zip(('right1','right2','top1','top2'),
                       (C(p),companion(q,p,j,i),companion(p,q,i,j),C(q))):
        confirm(row[key],ref)

    bounds = [(1,0,C(p)),(0,1,C(q))]
    f,g = C(i+p/(1+j)),C(j+q/(1+i))
    for swap in (False,True):
        s,t,m,k = (q,p,j,i) if swap else (p,q,i,j)
        if k<s:
            bounds.append((1,1,C(s)+C(t/(1+k))))
        else:
            bounds.append((1,1,C(t+k)))
    if max(a,b)<1:
        bounds.extend([(1,1,f+g),(2,1,C(p+i)+g+C(p)-C(j)),(1,2,C(q+j)+f+C(q)-C(i))])
    elif not strong:
        bounds.append((1,2,C(q+j)+f+C(q/(1+i))) if a>=1 else (2,1,C(p+i)+g+C(p/(1+j))))
    remaining = list(bounds)
    for item in row['outer_rows'].split(' | '):
        c,d,pair = item.split()
        lo,hi = map(D,pair[1:-1].split(','))
        found = next((r for r in remaining if r[:2] == (int(c),int(d)) and lo-TOL <= r[2] <= hi+TOL),None)
        check(found,item,bounds)
        confirm(pair,found[2])
        remaining.remove(found)
    check(not remaining)
    splits=[]
    for item in row['packing'].split(' | '):
        su,sv,*pairs = item.split()
        u,v=number(su),number(sv)
        check(0<=u<=p and 0<=v<=q)
        cap=[]
        for own,private,unseen,all_cross in ((p,u,a*v,i),(q,v,b*u,j)):
            for wanted,other in ((private,unseen),(own,unseen),(private,all_cross),(own,all_cross)):
                cap.append(C(wanted+other)-C(unseen))
        check(len(pairs)==8)
        for pair,r in zip(pairs,cap):
            confirm(pair,r)
        splits.append(cap)
    rows = bounds+[(-1,0,ZERO),(0,-1,ZERO)]
    candidates=[]
    for (c,d,s),(e,f,t) in combinations(rows,2):
        det = c*f-d*e
        if det:
            x,y=(s*f-d*t)/det,(t*c-e*s)/det
            if all(c*x+d*y<=v+TOL for c,d,v in rows):
                if not any(abs(x-r)<TOL and abs(y-s)<TOL for r,s in candidates):
                    candidates.append((x,y))
    for item in row['vertices'].split(' | '):
        ox,oy,rx,ry,k,z,w=item.split()
        found=next(((x,y) for x,y in candidates
                    if abs(D(ox[1:-1].split(',')[0])-x)<=D('2.1e-15')
                    and abs(D(oy[1:-1].split(',')[0])-y)<=D('2.1e-15')),None)
        check(found,item,candidates)
        candidates.remove(found)
        x,y=found
        confirm(ox,x)
        confirm(oy,y)
        loss=ZERO if strong else HALF
        r,s=max(ZERO,x-loss),max(ZERO,y-loss)
        confirm(rx,r)
        confirm(ry,s)
        A,B,E,G,a2,b2,e2,g2=splits[int(k)]
        # Recover least feasible common rates by iterative lower-bound propagation.
        l1=l2=ZERO
        for _ in range(4):
            l1,l2=max(l1,r-A,r+l2-E),max(l2,s-a2,s+l1-e2)
        confirm(z,l1)
        confirm(w,l2)
        check(l1<=r+TOL and l2<=s+TOL)
        for lhs,rhs in zip((r-l1,r,r-l1+l2,r+l2,s-l2,s,s-l2+l1,s+l1),splits[int(k)]):
            check(lhs<=rhs+TOL,lhs,rhs)
    check(not candidates,candidates)


if __name__=='__main__':
    with open(sys.argv[1] if len(sys.argv)>1 else 'grid.csv',encoding='utf-8',newline='') as f:
        for count,row in enumerate(csv.DictReader(f),1):
            verify(row)
    print('Python',platform.python_version(),'standard library only, deterministic, no seed')
    print('PASS. Decimal cross-check at precision 70 on',count,'rows and',N,'intervals.')
    print('Numerical transcription check only, comparison tolerance 1e-52.')
