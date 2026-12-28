"""Arithmetic checks for Corollary 5.2 and the multiplicity estimate.
These comparisons do not prove the underlying geometric or analytic lemmas.
"""
from fractions import Fraction as Q
from math import factorial
if not __debug__:
    raise RuntimeError("Assertions required")
# e^24 > X in I. In II e^2400 > 2^2400.
assert sum(Q(24**j,factorial(j)) for j in range(50))>15*10**9
assert 2**2400>10**21
for X,L0,A in [(15*10**9,1,Q("6.9")),(10**21,100,Q(".69"))]:
    assert ((Q(".30")*X**2-Q(".5"))*A-1)/L0**8>3*10**20
def excluded(a):
    return 64*a**3 >= 25*(15*10**9)**2
assert excluded(4446117) and not excluded(4446116)
# Normalise d by L^5, T by L^7. Each floor costs less than one.
d=185*10**11
D=d-150
T=2*10**18
t=T-1
assert (10**8)**2//4>16*10**13
assert 16*10**13<Q(".001")*t-1
assert Q(3165,100)<Q(D**3,50*T**2)<Q(d**3,50*t**2)<Q("32.01")
assert Q("31.65")<32*(1-Q(3,400000))**2
assert 32*Q(T,t)<Q("32.000000001")
assert (1+Q(3,399997))**3<Q("1.001")
assert 6*10**6*D>55*T
assert (10**8*D)**2>50*(55*T)**2
assert Q(".099")*t-1>Q(".0989")*t
h=Q("1.001")*Q("32.01")
assert 65*Q(".999")>2*h
assert Q(".0989")**2*D/50>6*h
c=6*h*(1/Q(".9")**2+1/(55*Q(".0989")))
assert c<Q("272.692")<280

# Appendix A.4. Divide C by LT and use L >= 1.
c3 = Q(185*10**11,1999*10**15)*(Q("2.02")*240+110*141**2)
c2 = Q(32*10**13,1999*10**15)*(240+Q("1.001")*100*33**2)
assert c3 < Q("20.25") and c2 < Q("17.49")
assert max(c3+32,c2+Q("35.6")) < Q("53.1")
assert Q("3.38")*Q("31.65")/2-Q(".01") > Q("53.4")
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
pi=F(355,113)
def expbounds(x,n=130):
 x=F(x)
 v=sum(x**k/factorial(k) for k in range(n))
 return v,v+x**n/factorial(n)/(1-x/(n+1))
assert expbounds('6.9')[1]<1000<expbounds(7)[0]
assert expbounds('.69')[1]<2<expbounds('.7')[0]
assert 2*2<expbounds('1.5')[0]
assert F('.242')+F('.75')<1
for a,t,c,L,X,amin,cap,margin in [(1000,'.999','.601',1,15*10**9,'6.9',33,465*10**18),(2,'.94','.62',100,10**21,'.69',117,2*10**25)]:
 c=F(c);t=F(t)
 assert 512*pi*(F(1,50)+c*c/a**3)/t <cap
 assert (64*L if L==1 else 28)+2+cap<=100*L
 assert c*c <a**3
 assert expbounds(24)[0]**L>X
 v=((F('.30')*X**2-F(1,2))*F(amin)-F('.7'))/L**8
 assert v>margin>3*10**20

assert (1-F('1.6')*F('.601'))**2*1000>F('.93')**2
assert 1-F('1.6')*F('.601')>0
assert 64*4446116**3<25*(15*10**9)**2<64*4446117**3
assert F('2.9')**10*10**240*4**753<(F('6.274')*10**69)**10
assert expbounds(12)[0]>110592
d=json.loads((Path(__file__).resolve().parents[1]/'finite/finite.json').read_text())
assert d['total']==4999999 and d['pares']==15778
for b in d['blocos']:
 assert int(b['X'])==(10**21 if b['inicio']<1000 else 15*10**9)
 assert int(b['minimo_piso_GS2'])>9*int(b['X'])**2
assert len(d["blocos"])==101
from hashlib import sha256
assert d["sha256_programa"]==sha256((Path(__file__).resolve().parents[1]/"finite/verify.py").read_bytes()).hexdigest()
print("Section 5 and Appendix A: selected inequalities passed.")
