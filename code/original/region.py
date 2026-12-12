#!/usr/bin/env python3
"""Exact finite tests for the small-interference and Z-channel arcs.

Run python3 code/region.py --out data . The companion benchmarks.py supplies
intervals and classical formulas. All checks use rational arithmetic.
All displayed rate intervals are in bits per real channel use.
"""
import argparse
import csv
import platform
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from benchmarks import check,check_point,corners,inside,interval,noisy,outer,vertices

# The variable first range uses the actual larger received power.
# Remaining rows list (minimum direct power, interference cap, tau, h).
REGIMES=((F(4),F(1,13),F(5,2),F(9,5)),
         (F(5),F(1,10),F(7,2),F(2)),
         (F(7),F(1,8),F(26,5),F(2)),
         (F(20),F(1,6),F(16),F(2)),
         (F(150),F(1,5),F(120),F(2)))
EXAMPLE=(F(1,800),F(1,1200),F(12),F(40))
Z1=(F(1,5),F(0),F(800),F(100))
Z2=(F(1,4),F(0),F(48),F(8))
Z3=(F(1,4),F(0),F(19,4),F(2))
Z4=(F(1,4),F(0),F(37,9),F(4,3))


def bits(v):
    """v is 2**(2*rate); interval expects 2**(12*rate)."""
    return interval(v**6)


def scaled_bounds(v):
    """Conservative endpoints scaled by 10**15 for weighted comparisons."""
    return tuple(int(s.replace('.','')) for s in bits(v)[1:-1].split(','))


def reflect(point):
    a,b,p,Q=point
    return b,a,Q,p


def z_condition(a,p,T):
    """Rational margins for the optimized Z condition at a private power T."""
    v=a*T
    q=(a+v)/(1-a)
    d=p/(1+v)-1
    # d>=q>0 before squaring d >= (2+q)/sqrt(1+q).
    return q,d-q,d*d*(1+q)-(2+q)**2


def fixed_z(R,X):
    """The simpler sufficient instance with tau=5/2."""
    return R>=F(25,6) and X>=F(15,2) and X-R>=F(3,2)


def z_parameters(a,p,Q,T):
    check(0<a<1 and p>0 and 0<=T<=Q and Q>0)
    v=a*T
    R=(1+p+v)/(1+v)
    X=(1+p+v)/(a+v)
    q,linear,squared=z_condition(a,p,T)
    check(q>0 and linear>=0 and squared>=0,
          'optimized Z condition',a,p,Q,T,q,linear,squared)
    check(X-R==(1-a)*(1+p+v)/((1+v)*(a+v))==R/q)
    m=1+p+v
    U,V=p/m,v/m
    check(U<1 and V*X<1)
    n11=1-U-V
    check(n11==1/m)

    def rational_witness(tau):
        check(tau>2)
        h=tau/(tau-1)
        t0=tau+h
        beta=tau*tau/(tau-h)
        e=R+tau-1
        check(max(e,beta)<=X and t0<=R)
        check(0<h<tau and 1/tau+1/h==1 and beta==tau+tau/(tau-2))
        n22=1-(tau-1)*V
        det=n11*n22-(tau-1)*V**2
        check(det==(1-U)*(1-V*e)>0)
        check(e==1/(1-U)+tau-1)
        return t0,beta
    if fixed_z(R,X):
        check(rational_witness(F(5,2))==(F(25,6),F(15,2)))
    # Independently verify the minimizing witness in either branch.
    if q**3>=4*(1+q):
        _,beta=rational_witness(2*X/R)
        check(beta*R==(2+q)*X)
    else:
        # s=sqrt(1+q), tau=1+s. All quantities squared below are positive.
        # U(tau)=2+s+1/s, V(tau)=s(s+1)/(s-1), e=R+s.
        check(R>2 and (R-2)**2*(1+q)>=(2+q)**2)
        check(X>1 and (X-1)**2*(1+q)>=(X+1+q)**2)
        check(X>R and (X-R)**2>=1+q)
        # det=(1-U)(1-V*e) >= (1-U)(1-V*X).
        check((1-U)*(1-V*X)>0)
    return R,X


def eligible(a,b,p,Q):
    """All choices (row, tau, h, s) with both direct and cross-power bounds."""
    c=max(a*Q,b*p)
    low=min(p,Q)
    if 0<c<=F(1,20) and low>=3+10*c:
        eps=10*c
        yield 'two_variable',2+eps/2,F(2),3/eps
    for lower,upper,tau,h in REGIMES:
        if low>=lower and c<=upper:
            yield 'two_'+str(lower),tau,h,F(2)


def domain(a,b,p,Q):
    """Return the applicable case, checking all domain restrictions."""
    check(0<=a<1 and 0<=b<1 and a+b>0 and min(p,Q)>0)
    if a==0 or b==0:
        if a==0:
            a,b,p,Q=b,a,Q,p
        z_parameters(a,p,Q,Q)
        return 'Z'
    for name,_,_,_ in eligible(a,b,p,Q):
        return name
    raise ValueError('Outside stated bounds on powers or received interference.')


def weight(a,b,p,T):
    """Ratio favoring the unsplit user. T is the other private power."""
    u=b*p
    return (1+a*T)*(1+p-a*(1+u))/(a*p*(1+u+T))


def slope_check(a,b,p,T):
    u=b*p
    v=a*T
    dr1=a/(1+p+v)-a/(1+v)
    dr2=1/(1+u+T)-a/(1+p+v)
    dw=(1+p-a*(1+u))*(a*(1+u)-1)/(a*p*(1+u+T)**2)
    w=weight(a,b,p,T)
    check(dr1<0 and dr2>0 and dw<0 and w==-dr2/dr1 and w>1)
    return w


def matrix(U,V,h,x,t,beta):
    """T has entries x,z,t and z^2=h*x^2. Check physical covariance and
    scalar comparison data using exact squared off-diagonals only.
    """
    check(x>0 and x*U<1 and beta>t>h*x>0 and beta*V<1)
    z2=h*x*x
    eta=z2/t
    d=z2/(beta-t)
    R=x-eta
    check(x*t>z2 and R>0)
    check((x-R)*t==z2 and d*(beta-t)==z2)
    n11=1-x*(U+h*V)
    n22=1-V*(t-h*x)
    n12sq=V*V*h*x*(t-h*x)
    det=n11*n22-n12sq
    check(n11==h*x and n22>0 and det>0)
    check(det==h*x*(1-V*(1+V)*(t-h*x)))
    den=x*t-z2
    check(t/den>U and x/den>V)
    check((t/den-U)*(x/den-V)>z2/den**2)
    e=h*x/(1-U*x)+t-h*x
    check(e==t+U*x/(1+V) and 0<e and e*V<1)
    return (x,z2,t,beta,e,eta,d,R,det)


def parameters(a,b,p,Q,T,choice=None):
    """Always in local order: user 1 unsplit, user 2 splits."""
    check(0<=T<=Q and a>0)
    w=slope_check(a,b,p,T)
    if b==0:
        R,X=z_parameters(a,p,Q,T)
        check(w==1+(X-R)/(R-1))
        check(w==(1+a*T)*(1+p-a)/(a*p*(1+T)))
        return w,('',)*(1+6+18)+(R,X,X-R)
    if choice is None:
        choice=next(eligible(a,b,p,Q))
    case,tau,h,s=choice
    u,v=b*p,a*T
    q=1/(1+v)
    M,J=1+p+v,1+T+u
    x1,x2=1/(b*M),1/(a*J)
    check(0<h<tau and s*v<1)
    t1=tau/M
    t0=(tau+h)/M
    beta1=tau*tau/((tau-h)*M)
    first=matrix(u,v,b,x1,t1,beta1)
    _,_,_,_,e1,eta1,d1,L1,_=first
    alpha=x1/h
    check(t1<t0<=q<e1<=s and t0<beta1<=s)
    check(e1==q+(tau-1)/M)
    check(L1==x1*(1-1/tau) and eta1+d1==alpha<=L1)
    check(alpha*u<1 and v*max(beta1,e1)<1)
    lam=(x2-q)/(e1-t1)
    check(lam==w-1 and lam>1)
    D=1-s*a*J
    check(0<D<1 and x2>s)
    beta2=35/(6*J*D)
    t2=3*beta2/5
    second=matrix(v,u,a,x2,t2,beta2)
    _,_,_,_,e2,eta2,d2,L2,_=second
    m=max(beta2,e2)
    check(u*m<1)
    check(2*eta2+d2==x2-s and L2==s+eta2+d2)
    check(lam*(q-t1)+(lam-1)*(e1-q)==x2-e1)
    # The direct-input slope cost is paid from its derivative surplus.
    surplus=lam*(L1-max(alpha,m))-(m-t2)
    check(surplus>=0 and L1>=max(alpha,m),a,b,p,Q,T,choice,surplus)
    return w,(surplus,tau,h,s,t0,alpha,m)+first+second+('','','')


def mac(a,b,p,Q,T):
    """Conditional two-input MAC and public-first decoding tests."""
    u,v=b*p,a*T
    n1,n2=1+v,1+u
    c=Q-T
    check(0<=T<=Q and a*(1+u)<1)
    common=1+a*c/(n1+p)
    at2=1+c/(n2+T)
    check(1<=common<=at2 and ((common==at2)==(T==Q)))
    priv1=1+p/n1
    priv2=1+T/n2
    rows=[]
    for private,noise,received,rate,first in ((p,n1,a*c,priv1,common),
                                             (T,n2,c,priv2,at2)):
        private_mi=1+private/noise
        public_mi=1+received/noise
        joint_mi=1+(private+received)/noise
        check(rate==private_mi and common<=public_mi and rate*common<=joint_mi)
        check(first*rate==joint_mi)
        rows.extend((private_mi,public_mi,joint_mi))
    check(priv1==1/(1-p/(1+p+v)))
    check(priv2==1/(1-T/(1+T+u)))
    check(priv1*priv2*common==(1+p+a*Q)*priv2/(1+v))
    return priv1,priv2*common,common,at2,rows


def optimal(a,b,p,Q,w1,w2):
    """Exact factor pair, local orientation and private power for a support."""
    a,b,p,Q,w1,w2=map(F,(a,b,p,Q,w1,w2))
    case=domain(a,b,p,Q)
    check(min(w1,w2)>=0 and max(w1,w2)>0)
    swap=a==0 if case=='Z' else w2>w1
    if swap:
        a,b,p,Q,w1,w2=b,a,Q,p,w2,w1
    H=(1+p-a*(1+b*p))/(a*p)
    if w1*(1+b*p)>=w2*H:
        T=F(0)
    elif w1*(1+b*p+Q)<=w2*H*(1+a*Q):
        T=Q
    else:
        T=(w2*H-w1*(1+b*p))/(w1-w2*H*a)
        check(0<T<Q)
    w,_=parameters(a,b,p,Q,T)
    if T==0:
        check(w1>=w*w2)
    elif T==Q:
        check(w1<=w*w2)
    else:
        check(w1==w*w2)
    r,s,_,_,_=mac(a,b,p,Q,T)
    return ((s,r) if swap else (r,s)),swap,T


def supporting_lines(samples,counts):
    unique={(x,y):(scaled_bounds(x),scaled_bounds(y)) for x,y,_,_ in samples}
    for x,y,w1,w2 in samples:
        a=w1.numerator*w2.denominator
        b=w2.numerator*w1.denominator
        xi,yi=unique[x,y]
        lower=a*xi[0]+b*yi[0]
        for (r,s),(ri,si) in unique.items():
            if (r,s)!=(x,y):
                check(lower>a*ri[1]+b*si[1],x,y,r,s,w1,w2)
                counts['support_comparisons']+=1


def z_vertices(point,writer,counts):
    """Compare the entire real ETW polygon after half-bit coordinate shifts
    to actual Z-arc points. Use no reciprocal of the missing gain.
    """
    swap=point[0]==0
    a,b,p,Q=reflect(point) if swap else point
    check(b==0 and 0<a<1)
    right=(1+p,1+a*Q/(1+p))
    top=(1+p/(1+a*Q),1+Q)
    maxsum=top[0]*top[1]
    # The nonredundant Z rows are individual rates and the TIN sum.
    pairs={(F(1),F(1)),(1+p,F(1)),(F(1),1+Q),top,(1+p,maxsum/(1+p))}
    exact={(x**6,y**6) for x,y in pairs}
    rows=outer(a,b,p,Q)
    check(exact==set(vertices(rows)))
    check(max(x*y for x,y in pairs)==maxsum)
    for ox,oy in sorted(pairs):
        x,y=max(F(1),ox/2),max(F(1),oy/2)
        T=Q if x<=top[0] else (p/(x-1)-1)/a
        check(0<=T<=Q)
        r,s,common,second,macs=mac(a,b,p,Q,T)
        check(r>=x and s>=y and inside(r**6,s**6,rows))
        def orig(x,y):
            return (y,x) if swap else (x,y)
        writer.writerow([*point,1 if swap else 2,T,
             *map(bits,orig(ox,oy)),*map(bits,orig(x,y)),*map(bits,orig(r,s)),
             bits(common),bits(second),*map(bits,macs)])
        counts['Z_ETW_vertices']+=1
    check(inside(right[0]**6,right[1]**6,rows))
    return [right,top] if not swap else [tuple(reversed(top)),tuple(reversed(right))]


def run_channel(point,steps,counts,cw,gw,zw):
    a,b,p,Q=point
    case=domain(*point)
    counts['domain_'+case]+=1
    check(noisy(*point)=='strict')
    tin=(1+p/(1+a*Q),1+Q/(1+b*p))
    rows=outer(*point)
    if case=='Z':
        local=reflect(point) if a==0 else point
        A,_,P,L=local
        R,X=z_parameters(A,P,L,L)
        q,lin,sq=z_condition(A,P,L)
        counts['Z_fixed' if fixed_z(R,X) else 'Z_optimized_only']+=1
        counts['Z_linear_branch' if q**3>=4*(1+q) else 'Z_radical_branch']+=1
        if point in (Z4,reflect(Z4)):
            check((q,R,X)==(F(7,9),F(49,12),F(28,3)))
            check(sq==0 and lin>0 and not fixed_z(R,X))
            check(z_condition(A,P-F(1,10**9),L)[2]<0)
        edge=z_vertices(point,zw,counts)
        orientations=(a==0,)
    else:
        gw.writerow(check_point(point,counts))
        edge=corners(*point)
        check(edge==[(1+p,1+a*Q/(1+p)),(1+b*p/(1+Q),1+Q)])
        vs=vertices(rows)
        for k,limit in enumerate((1+p,1+Q)):
            check(tin[k]<=limit<F(6,5)*tin[k])
            check(all(v[k]<=(F(6,5)*tin[k])**6 for v in vs))
        check(max(x*y for x,y in vs)<(2*tin[0]*tin[1])**6)
        orientations=(False,True)
    samples=[]
    for swap in orientations:
        counts['oriented_arcs']+=1
        A,B,P,R=reflect(point) if swap else point
        choices=tuple(eligible(A,B,P,R)) if case!='Z' else ()
        if choices:
            check(choices[0][0]==case)
        prev=None
        for k in range(steps+1):
            split=F(k,steps)
            T=R*split
            r,s,common,at2,mrows=mac(A,B,P,R,T)
            w,details=parameters(A,B,P,R,T)
            if choices:
                counts['matrix_pairs_'+case]+=1
                for alt in choices[1:]:
                    altw,_=parameters(A,B,P,R,T,alt)
                    check(altw==w)
                    counts['matrix_pairs_'+alt[0]]+=1
            x,y=(s,r) if swap else (r,s)
            check(inside(x**6,y**6,rows))
            check(x*y<=tin[0]*tin[1])
            check((x*y==tin[0]*tin[1])==(k==steps))
            if prev is not None:
                check(r<prev[0] and s>prev[1] and w<prev[2])
            prev=(r,s,w)
            if k==0:
                check((x,y)==edge[int(swap)])
            if k==steps:
                check((x,y)==tin)
                if case=='Z':
                    check((x,y)==edge[1-int(swap)])
            w1,w2=(F(1),w) if swap else (w,F(1))
            pair,solswap,solT=optimal(*point,w1,w2)
            check(pair==(x,y) and solswap==swap and solT==T)
            counts['samples_'+('Z' if case=='Z' else 'two')]+=1
            counts['MAC_subset_tests']+=6
            counts['ETW_row_tests']+=len(rows)
            counts['slope_inversions']+=1
            if point in (EXAMPLE,Z1,Z2,Z3,Z4) and not swap and split in (0,F(1,2),1):
                print('Example a',a,'b',b,'P1',p,'P2',Q,'T',T,'w',w)
                print(' Rate factors',x,y,'Rate intervals',bits(x),bits(y))
                print(' Public at both receivers',bits(common),bits(at2),
                      'Private rates',bits(mrows[0]),bits(mrows[3]))
            samples.append((x,y,w1,w2))
            cw.writerow([*point,case,1 if swap else 2,split,T,x,y,bits(x),bits(y),
                bits(x*y),bits(common),bits(at2),*map(bits,mrows),w1,w2,w-1,*details])
    for weights,expected in [((1,1),tin),((1,0),edge[0]),((0,1),edge[1])]:
        check(optimal(*point,*weights)[0]==expected)
        counts['corner_or_sum_supports']+=1
    for w1,w2 in [(F(1,7),F(23,11)),(F(23,11),F(1,7)),(F(25),F(2))]:
        pair,_,_=optimal(*point,w1,w2)
        check(optimal(*reflect(point),w2,w1)[0]==pair[::-1])
        counts['reflected_generic_supports']+=1
    supporting_lines(samples,counts)


def default_points():
    points={}
    for powers,received in (
        ([F(301,100),F(31,10),1000],[F(1,10000),F(1,1000)]),
        ([F(31,10),4,1000],[F(1,100)]),
        ([F(7,2),4,1000],[F(1,10000),F(1,100),F(1,20)]),
        ([4,5,1000],[F(1,10000),F(1,20),F(1,13)]),
        ([5,7,1000],[F(1,10000),F(1,13),F(1,10)]),
        ([12,40,1000],[F(1,10000),F(1,100),F(1,20)]),
        ([7,8,1000],[F(1,10000),F(1,20),F(1,8)]),
        ([20,1000],[F(1,10000),F(1,8),F(1,6)]),
        ([150,1000],[F(1,10000),F(1,6),F(1,5)])):
        for i,j,p,Q in product(received,received,powers,powers):
            points[i/Q,j/p,F(p),F(Q)]=None
    for ai,bi,p,Q in ((240,240,12,12),(800,1200,12,40),(240,100000,5000,12),
                       (2000,2000,100,100),(1000000,240,12,50000),(256,256,F(64,5),F(64,5))):
        pt=(F(1,ai),F(1,bi),F(p),F(Q))
        points[pt]=points[reflect(pt)]=None
    for pt in (Z1,Z2,Z3,Z4,(F(1,800),F(0),F(12),F(40)),(F(1,4),F(0),F(51,10),F(2)),
               (F(1,2),F(0),F(37,4),F(2)),(F(1,2),F(0),F(25,2),F(3))):
        points[pt]=points[reflect(pt)]=None
    return points


def run():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=Path('.'))
    ap.add_argument('--steps',type=int,default=20)
    ap.add_argument('--point',nargs=4,action='append',type=F,default=[])
    args=ap.parse_args()
    check(args.steps>=1)
    points=default_points()
    for pt in args.point:
        points[tuple(pt)]=None
    args.out.mkdir(parents=True,exist_ok=True)
    counts=Counter()
    print('Python',platform.python_version(),'standard library only, deterministic, no seed')
    print('Channels',len(points),'steps per arc',args.steps)
    def handle(name):
        return (args.out/name).open('w',encoding='utf-8',newline='')
    with handle('region.csv') as c,handle('region-grid.csv') as g,handle('region-z.csv') as z:
        cw,gw,zw=(csv.writer(f,lineterminator='\n') for f in (c,g,z))
        gw.writerow(['a','b','P1','P2','regime','noisy','tin1','tin2','tin_sum',
            'right1','right2','top1','top2','outer_rows','packing','vertices'])
        fields=['x','z_squared','t','beta','e','eta','d','L','noise_det']
        mac_cols=['public_at_unsplit','public_at_split',
            'private_unsplit','public_given_private_unsplit','joint_unsplit',
            'private_split','public_given_private_split','joint_split']
        cw.writerow(['a','b','P1','P2','case','split_user','split_fraction','T',
            '2^(2R1)','2^(2R2)','R1','R2','sum',*mac_cols,'weight1','weight2','lambda',
            'derivative_surplus','tau','h','s','t0','alpha','m',*['unsplit_'+s for s in fields],
            *['split_'+s for s in fields],'Z_R','Z_X','Z_X_minus_R'])
        zw.writerow(['a','b','P1','P2','split_user','T','outer1','outer2','clipped1',
                     'clipped2','R1','R2',*mac_cols])
        for pt in points:
            run_channel(pt,args.steps,counts,cw,gw,zw)
    for key in sorted(counts):
        print(key,counts[key])
    print('PASS. All decisions exact. Display intervals have width <= 2e-15 bits per real use.')
    print('These finite parameter and feasibility checks do not certify any converse.')


if __name__=='__main__':
    run()
