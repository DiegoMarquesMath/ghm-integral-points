"""Small remaining cases on the Hatley--Stack family. Pure Python 3."""
from fractions import Fraction as F

def add(A, B):
    if A is None:
        return B
    if B is None:
        return A
    x, y = A
    u, v = B
    if x == u:
        if y == -v:
            return None
        slope = (3*x*x+1)/(2*y)
    else:
        slope = (v-y)/(u-x)
    z = slope*slope-x-u
    return (z, slope*(x-z)-y)

def multiples(R, bound):
    v = {0: None}
    for i in range(1, bound+1):
        v[i] = add(v[i-1],R)
        if v[i] is None:
            raise ArithmeticError("unexpected torsion")
        x, y = v[i]
        v[-i] = (x, -y)
    return v

for m in range(2,10):
    P, Q = (F(m**2), F(m)), (F(m**6), F(m**9))
    S = add(P,Q)
    v, w = multiples(P,23), multiples(S,23)
    found = set()
    for a in range(1,24,2):
        for c in range(-23,24):
            R = add(v[a],w[c])
            if R is None:
                raise ArithmeticError("unexpected relation")
            x, y = R
            if x.denominator == 1:
                if y.denominator != 1 or y*y != x**3+x-m**6:
                    raise ArithmeticError("point check failed")
                found.add((a,c))
    if found != {(1,0),(1,1),(1,-1)}:
        raise ArithmeticError((m,found))
    print("m =", m, sorted(found))
