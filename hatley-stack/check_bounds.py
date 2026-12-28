"""Exact numerical comparisons for Section 5 and Appendix B."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")

def unit_log(x):
    """Enclose log(x) for 1 <= x <= 2 by the atanh series."""
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    n = 80
    lo = 2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return lo, lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))

log2 = unit_log(Q(2))

def logs(x):
    x = Q(x)
    assert x >= 1
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    lo, hi = unit_log(x)
    return lo+k*log2[0], hi+k*log2[1]

def exp_bounds(x):
    x = Q(x)
    n = 100
    assert 0 <= x < n+1
    lo = sum(x**j/factorial(j) for j in range(n))
    return lo, lo+x**n/factorial(n)/(1-x/(n+1))

# Height comparison and coefficient growth.
assert Q(".97")**3+Q(".97")/16<1
assert (1-Q(1,(4*2**6)**2))**2>Q(".999")
assert logs(9)[1]/6<Q(".37")
assert logs(9)[1]/6+logs(Q(17,16))[1]/2<Q(".4")
assert logs(Q(1000,999))[1]/6<Q(".001")
assert logs(Q(1000,999))[1]/6+logs(4)[1]/8<Q(".175")
for m,d,lam in [(2,".001",".4"),(3,".175",".4"),
                (10,".175",".7"),(200000,".175",".9")]:
    assert (1-Q(lam))*logs(m)[0]>Q(".385")+Q("1.5")*Q(d)
assert 12**5<10**9  # 3*m^(-1.8) < 1/4 for m >= 10.
assert Q(3,4)*Q(1,10**10)+Q(1,8)*Q(1,10**2)<Q(1,6)
assert Q(1,2)*Q(1,2**8)+Q(2,9)<Q(1,4)
assert 24<10**3

# Hypotheses of Theorem 5.1 and the finite cutoff.
pi = Q(355,113)
assert 6*logs(9)[1]+2+1024*pi*(Q(1,50)+Q(5,18*2**4))<150
assert 2+1024*pi*(Q(1,50)+Q(5,18*10**4))<67
assert 6*12+67<150 and Q("6.5")*12>67
assert Q(".1")*Q("2.7")**72>3*10**20*Q("1.5")**8/log2[0]+3
assert exp_bounds(1)[0]>Q("2.7")
lo,hi=logs(200000)
assert lo>12  # L=A/8 beyond the cutoff.
assert (3*10**20*(hi/8)**8+hi+logs(3)[1])/(Q(".9")*lo*200000**4)<Q(".51")<Q(3,4)**2
assert hi/8<Q("1.53")
assert (3*10**20*Q("1.53")**8+hi+logs(3)[1])/(Q(".4")*log2[0])<(2*10**11)**2
assert (53*logs(10)[1]+log2[0]+logs(3)[1])/(Q(".4")*log2[0])<24**2
assert 2*(2*10**12)**2+(1+4*10**12)**2<(7*10**12)**2
# The rank-two saturation comparison.
alo,ahi=logs(10)
assert 3*(alo-Q(".175"))**2>(ahi+Q(".37"))*(2*ahi+Q(".4"))
assert 2*alo>Q("2.19")

# David's bound at m=10^23, M=3*m^2/4.
m=10**23
alo,ahi=logs(m)
h=12*ahi+12
z0=exp_bounds(1)[1]*h
z=Q(-(-z0.numerator//z0.denominator))  # outward integer rounding
D=Q("6.274")*10**69*(z+1)*(logs(z)[1]+h+1)**4*h**3
assert (D+logs(12)[1])/(Q(".9")*alo*(Q(3,4)*m*m)**2)<Q(".21")
# David's constant, without a floating-point exponent.
assert Q("2.9")**10*10**240*4**753<(Q("6.274")*10**69)**10
print("Hatley--Stack: all selected rational comparisons passed.")
