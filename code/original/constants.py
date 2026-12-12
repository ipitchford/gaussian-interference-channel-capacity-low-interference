"""Exact comparison tables, threshold, polynomial checks and an extrapolation test."""
from fractions import Fraction as F
from benchmarks import interval
import platform
if not __debug__:
    raise RuntimeError("Assertions required")
print("Python",platform.python_version(),"standard library, deterministic")
def certify(p,c,t,h,s,lo,up,small,cap):
    j=(1+c)/(p+1+c)
    r=c*(1+c)/p
    D=1-s*(c+r)
    B=35/(6*(1-s*r))
    J=(c+r)/(1-r)
    A=7*r/(3*D*(1-r))
    L=(1-j)*(1-1/t)*(1+1/c)
    S=(1-j)*(1-1/t-1/h)*(1+1/c)
    assert t>h>0 and t>1 and (t+h)*j<=1 and t*t<=s*(t-h)*(1+p)
    assert D>F(1,2) and s>=2 and c/p<=F(1,35)
    assert max(B,3*B/5+1)<1+1/c
    assert L*1000>=lo>up>=1000*max(B+A,3*B/5+1+J)
    assert S*1000>=small>cap>=1000*max(A,J)
    print("p c tau h s j r D B J A L S",p,c,t,h,s,j,r,D,B,J,A,L,S)
for p,c,t,h,lo,up,small,cap in [
     (4,F(1,13),F(5,2),F(9,5),6618,6147,490,100),
     (5,F(1,10),F(7,2),F(2),6440,6172,1932,125),
     (7,F(1,8),F(26,5),F(2),6262,6145,2385,149),
     (20,F(1,6),F(16),F(2),6200,5985,2893,179),
     (150,F(1,5),F(120),F(2),5902,5859,2926,202)]:
    certify(p,c,t,h,F(2),lo,up,small,cap)
# Uniform rational envelopes. Dependence on epsilon is treated analytically in §5.
r=F(7,20)*F(1,20)
D=1-F(81,200)
assert F(35,6)/(1-F(21,200))<F(652,100)
assert 7*r/(3*D*(1-r))<F(71,1000)
assert (F(1,20)+r)/(1-r)<F(69,1000)
assert F(3,4)*F(1,2)*21>F(6591,1000) and F(3,4)*F(10,9)>F(71,1000)
for e in [F(1,2),F(1,10),F(1,100),F(1,10**9)]:
    certify(3+e,e/10,2+e/2,F(2),3/e,7875,6591,833,71)
# §8 fixed endpoint checks. Convexity and monotonicity in the manuscript.
g=F(1,23)
q=(1+g)/2
s=F(51,100)
r=F(4,5)
for t,margin in [(F(1,5),F(1,6900)),(F(2,5),F(167,2300))]:
    assert r-s-g/t-g/(r-t)==margin>0
    assert q>t+g/t
    print("first path t, margin",t,margin)
R=1-5*g/2
beta=g/(1-5*g)
assert F(5,2)-1/(1-5*g)-1/(R-beta)==F(40,1557)
for t in (F(1,5),beta):
    margin=R-t-g/t-g/(R-t)
    assert margin>0
    print("extension t, margin",t,margin)
assert 4*F(6,5)**2<35
for n in range(23,1001):
    g=F(1,n)
    v=(1-g)/(1+g)
    qstar=v/g
    K=(1+g)**2/(4*g)
    beta=g/(1-5*g)
    ratio=(1+g)*(1-5*g)**2-2*g*(1-5*g)
    assert (1+g-2*beta)/(g*beta**2)==ratio/g**3
    assert 0<ratio<1-g
    P0=qstar+(1-g)/g**3
    assert P0==(1-g**3)/(g**3*(1+g))
    assert (1+v)**2*K==1/g and K**2>1/g
    assert (1+qstar/(1+v))**2==(1+(1+g)*qstar)*K
    # Match coefficients of a quadratic in total power P.
    assert (1+qstar)**2-1/g==g**2*qstar*P0
    assert 2*g*(1+qstar)-(1+g)/g==-g**2*(qstar+P0)
    if n in (23,24,27,42,80,100,200,400):
        print("g",g,"isolated P",qstar,"each TIN MI",interval((1+qstar/(1+v))**6))
print("g=1/2, P=8. Extrapolated maximum sum",interval(F(13)**6))
print("Orthogonal active MI and sum",interval(F(17)**6),"each",interval(F(17)**3))
print("PASS")

