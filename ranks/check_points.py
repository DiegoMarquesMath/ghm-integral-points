"""Exact lower rank bounds. Run with Python 3.9+ without -O."""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError("Assertions required")
primes = [p for p in range(3,1500,2) if all(p%d for d in range(2,isqrt(p)+1))]

def witnesses(data):
    a=data['a']
    pts=[tuple(map(Fraction,P)) for P in data['points']]
    for x,y in pts:
        assert y*y+y==x**3-a*a*x
    rows={}
    for p in primes:
        if (64*a**6-27)%p==0 or any(x.denominator%p==0 for x,y in pts):
            continue
        xs=[x.numerator*pow(x.denominator,-1,p)%p for x,y in pts]
        for r in range(p):
            if (4*r**3-4*a*a*r+1)%p or r in xs:
                continue
            mask=sum(1<<i for i,x in enumerate(xs) if pow(x-r,p//2,p)==p-1)
            while mask:
                k=mask.bit_length()-1
                if k not in rows:
                    rows[k]=(mask,p,r)
                    break
                mask ^= rows[k][0]
            if len(rows)==data['lower']:
                return [(q,u) for _,q,u in rows.values()]
    raise ValueError((a,len(rows),data['lower']))

if __name__=='__main__':
    data=json.loads(Path('ranks.json').read_text())
    assert [d['a'] for d in data]==list(range(2,401))
    for d in data:
        assert d['witnesses']==[list(w) for w in witnesses(d)]
    print(len(data),"lower bounds verified.")
