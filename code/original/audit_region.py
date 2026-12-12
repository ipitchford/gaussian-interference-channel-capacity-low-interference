#!/usr/bin/env python3
"""Numerical transcription audit of arc and Z vertex intervals.

No imports from the certificate code. Uses 70-digit decimal arithmetic.
Run python3 code/audit_region.py data
"""
import csv
import platform
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

getcontext().prec=70
TOL=D('1e-52')
ZERO=D(0)
HALF=D('0.5')
LOG4=D(4).ln()
N=0


def check(ok,*details):
    if not ok:
        raise ArithmeticError(details)


@lru_cache(maxsize=50000)
def decimal(s):
    x=Fraction(s)
    return D(x.numerator)/D(x.denominator)


@lru_cache(maxsize=50000)
def entropy(variance):
    """Gaussian entropy relative to variance one, bits per real use."""
    return variance.ln()/LOG4


def confirm(entry,value):
    global N
    l,h=map(D,entry[1:-1].split(','))
    check(l-TOL<=value<=h+TOL and 0<=h-l<=D('2e-15'),entry,value)
    N+=1


def rates(row):
    def num(key):
        return decimal(row[key])
    a,b,p,Q,T=map(num,('a','b','P1','P2','T'))
    flip=row['split_user']=='1'
    check(row['split_user'] in ('1','2'))
    if flip:
        a,b,p,Q=b,a,Q,p
    check(a>0 and b>=0 and 0<=T<=Q)
    priv=[]
    pub=[]
    for name,total,nonpublic,irreducible,own in (
        ('unsplit',1+p+a*Q,1+p+a*T,1+a*T,p),
        ('split',1+Q+b*p,1+T+b*p,1+b*p,T)):
        public=entropy(total)-entropy(nonpublic)
        private=entropy(nonpublic)-entropy(irreducible)
        conditional=entropy(total-own)-entropy(irreducible)
        joint=entropy(total)-entropy(irreducible)
        confirm(row['public_at_'+name],public)
        confirm(row['private_'+name],private)
        confirm(row['public_given_private_'+name],conditional)
        confirm(row['joint_'+name],joint)
        priv.append(private)
        pub.append(public)
    check(pub[0]<=pub[1]+TOL)
    r,s=priv[0],priv[1]+min(pub)
    x,y=(s,r) if flip else (r,s)
    confirm(row['R1'],x)
    confirm(row['R2'],y)
    if 'split_fraction' in row:
        confirm(row['sum'],x+y)
        check(abs(T-Q*num('split_fraction'))<TOL)
        check(abs(entropy(num('2^(2R1)'))-x)<TOL)
        check(abs(entropy(num('2^(2R2)'))-y)<TOL)
        d1=a/(1+p+a*T)-a/(1+a*T)
        d2=1/(1+b*p+T)-a/(1+p+a*T)
        w1,w2=num('weight1'),num('weight2')
        if flip:
            w1,w2=w2,w1
        check(abs(w1*d1+w2*d2)<TOL)
        check(abs((1+num('lambda'))*w2-w1)<TOL)
    return (a,b,p,Q),flip,(x,y)


def audit(directory):
    with (directory/'region.csv').open(encoding='utf-8',newline='') as f:
        for arcs,row in enumerate(csv.DictReader(f),1):
            rates(row)
    channels={}
    with (directory/'region-z.csv').open(encoding='utf-8',newline='') as f:
        for zs,row in enumerate(csv.DictReader(f),1):
            point,flip,(x,y)=rates(row)
            a,b,p,Q=point
            check(b==0)
            hi=entropy(1+p)
            top=entropy(1+Q)
            together=entropy(1+p+a*Q)-entropy(1+a*Q)+top
            candidates=channels.setdefault((point,flip),
                [(ZERO,ZERO),(hi,ZERO),(ZERO,top),(together-top,top),(hi,together-hi)])
            for j,(u,v) in enumerate(candidates):
                r,s=(v,u) if flip else (u,v)
                l1=D(row['outer1'][1:-1].split(',')[0])
                l2=D(row['outer2'][1:-1].split(',')[0])
                if max(abs(r-l1),abs(s-l2))<=D('2.1e-15'):
                    confirm(row['outer1'],r)
                    confirm(row['outer2'],s)
                    X,Y=max(ZERO,r-HALF),max(ZERO,s-HALF)
                    confirm(row['clipped1'],X)
                    confirm(row['clipped2'],Y)
                    check(X<=x+TOL and Y<=y+TOL)
                    candidates.pop(j)
                    break
            else:
                raise ArithmeticError('Missing or repeated vertex')
    check(all(not vs for vs in channels.values()))
    print('Python',platform.python_version(),'standard library only, deterministic, no seed')
    print('PASS. Decimal cross-check at precision 70 on',arcs,
          'arc samples and',zs,'Z vertices,',N,'intervals.')
    print('Numerical transcription check only, comparison tolerance 1e-52.')


if __name__=='__main__':
    audit(Path(sys.argv[1]) if len(sys.argv)>1 else Path('data'))
