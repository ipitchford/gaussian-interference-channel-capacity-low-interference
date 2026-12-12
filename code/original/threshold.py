"""Variable path thresholds. Rational certificates. No randomness."""
from fractions import Fraction as F
from platform import python_version

def ln_interval(x, m=128):
    assert x>=1
    if x>2:
        k=0
        while x>2:
            x/=2
            k+=1
        return tuple(a+k*b for a,b in zip(ln_interval(x,m),ln_interval(F(2),m)))
    z=(x-1)/(x+1)
    w=z
    val=F(0)
    for i in range(m):
        val+=2*w/(2*i+1)
        w*=z*z
    return val, val+2*w/((2*m+1)*(1-z*z))

def show(interval,d=14):
    k=10**d
    lo,hi=interval
    l=int(lo*k)
    u=-((-hi*k)//1)
    print(f"[{l//k}.{l%k:0{d}d}, {u//k}.{u%k:0{d}d}]")

print("Python",python_version())
def rates(p,Q,a,T):
    v=a*T
    R=(1+p+v)/(1+v)
    X=(1+p+v)/(a+v)
    assert R>=F(25,6) and X>=F(15,2) and X>=R+F(3,2)
    weight=1+(X-R)/(R-1)
    print("T, R, X, weight",T,R,X,weight)
    intervals=[]
    for ratio in ((1+p+v)/(1+v),1+T,(1+p+a*Q)/(1+p+v)):
        lo,hi=ln_interval(ratio,m=64)
        base=ln_interval(F(2))
        intervals.append((lo/(2*base[1]),hi/(2*base[0])))
    for inter in intervals:
        show(inter)
    show(tuple(x+y for x,y in zip(*intervals[1:])))

print("First user, second private, second public, second total rates in bits")
for T in [F(0),F(50),F(100)]:
    rates(F(800),F(100),F(1,5),T)
