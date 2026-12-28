from math import isqrt
from fractions import Fraction as F
def pts(a):
 L={}
 for x in range(-a,1000001):
  z=1+4*x*(x*x-a*a)
  if z>1 and isqrt(z)**2==z:L[x]=isqrt(z)//2
 for x in [a**4,4*a**4-2*a,4*a**4+2*a]:L.pop(x,None)
 return L
for a in [6,7,9,10,11,14,23,127]:
 l=pts(a)
 if a==127:
  def add(P,Q):
   if not P:return Q
   if not Q:return P
   x,y=P; u,v=Q
   if x==u and y!=v:return None
   m=F(y-v,x-u) if x!=u else F(3*x*x-a*a,2*y+1)
   h=m*m-x-u
   return h,m*(x-h)-1-y
  S={None}
  for P in [(0,0),(127,0),(-7,-336),(-68,884),(176,1616),(-33,-705)]:
   x,y=P
   assert y*y+y==x**3-a*a*x
   c=add(P,P)
   S={add(R,V) for R in S for V in [None,P,c,(x,-1-y),(c[0],-1-c[1])]}
  for R in S:
   if R and R[0].denominator==1 and R[1]>0 and R[0] not in [a**4,4*a**4-2*a,4*a**4+2*a]:l[int(R[0])]=int(R[1])
 print(a,len(l),sorted(l.items()),flush=True)
