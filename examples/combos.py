from itertools import product
from fractions import Fraction
from ast import literal_eval
from pathlib import Path
a=127
def add(P,Q):
    if P is None: return Q
    if Q is None: return P
    x,y=P
    u,v=Q
    if x==u and y!=v: return None
    b=Fraction(y-v,x-u) if x!=u else Fraction(3*x*x-a*a,2*y+1)
    z=b*b-x-u
    return z,b*(x-z)-1-y
def neg(P):return P[0],-1-P[1]
def multiples(P):
    Q=add(P,P)
    return [None,P,Q,neg(Q),neg(P)]
basis=[(0,0),(a,0),(-7,-336),(-68,884),(176,1616),(-33,-705)]
points=[multiples(P) for P in basis]
targets=literal_eval(Path(__file__).with_name('examples.txt').read_text().splitlines()[-1].split(' ',2)[2])
reps={}
for c in product(range(-2,3),repeat=6):
    R=None
    for i,k in enumerate(c): R=add(R,points[i][k])
    if R is None or R[0].denominator!=1: continue
    if R[1]<0: R=neg(R); c=tuple(-i for i in c)
    if R in targets: reps[R]=c
assert len(reps)==len(targets)==31
for x,y in targets:
    assert y*y+y==x**3-a*a*x
    print(x,y,*reps[x,y])
