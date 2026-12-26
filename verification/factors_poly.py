from collections import defaultdict
from math import comb
class Poly(dict):
 def __init__(self,d=0):
  if isinstance(d,int):d={(0,0,0):d}
  super().__init__((k,v) for k,v in d.items() if v)
 def __add__(self,b):
  t=defaultdict(int,self)
  for k,v in Poly(b).items():t[k]+=v
  return Poly(t)
 __radd__=__add__
 def __neg__(self):return Poly({k:-v for k,v in self.items()})
 def __sub__(self,b):return self+-b
 def __rsub__(self,b):return -self+b
 def __mul__(self,b):
  t=defaultdict(int)
  for (i,j,k),v in self.items():
   for (p,q,r),w in Poly(b).items():t[i+p,j+q,k+r]+=v*w
  return Poly(t)
 __rmul__=__mul__
 def __pow__(self,n):return Poly(1) if not n else self*self**(n-1)
 def sub(self,a,x,L):
  return sum((v*a**i*x**j*L**k for (i,j,k),v in self.items()),Poly(0))
 def deg(self,d=0):
  return max([k[d] for k in self]+[-1])
 def coeff(self,n,d=0):
  t={}
  for k,v in self.items():
   if k[d]!=n:continue
   b=list(k);b[d]=0;t[tuple(b)]=v
  return Poly(t)
 def __divmod__(self,b):
  key=max(b);c=b[key];r=self;q=Poly(0);t=Poly(0)
  while r:
   k=max(r);v=r[k]
   e=tuple(i-j for i,j in zip(k,key))
   if min(e)<0 or v%c:
    l=Poly({k:v});t+=l;r-=l
   else:
    l=Poly({e:v//c});q+=l;r-=l*b
  return q,t
 def __repr__(self):
  return ''.join(f'{self[k]:+}'+''.join(f'*{name}'+('' if i==1 else f'^{i}') for name,i in zip('axL',k) if i) for k in sorted(self,reverse=True)) or '0'
a,x,L=[Poly({k:1}) for k in [(1,0,0),(0,1,0),(0,0,1)]]
r=a*x+L;u=r+x;g=a+u;A=a+x
M=L*u*g+a*x*r
B=(a*A+L)*u*g+a*x*(r+a*g)-a*a*r
C=a*a*(r+a*g)
if __name__=='__main__':
 print('M,B,C',M,B,C)
 rem=M*C
 s=Poly(0)
 for i in range(2,-1,-1):
  q,r0=divmod(rem.coeff(4+i),B.coeff(4))
  print(i,'quot',q,'rem',r0)
  s+=q*a**i
  rem=M*C-s*(B+s)
 print('rem',rem)
