from factors_poly import *
H=a+x;k=x+1;D=L-x*x
V=(x+2)*L+2*x+1
G=(g+x)*a*(H+1)+H+L
W=g*(r+L*(g+x))+D
def test(theta):
 z=W+g*(G-V-x+theta)
 p=M*z*z-B*z*W-C*W*W
 return p
if __name__=='__main__':
 for j in [0,1]:
  p=test(j)
  print('deg,len',p.deg(),len(p))
  for s in (g,r,W,M,H,L):
   q,t=divmod(p,s)
   if not t:print('factor',s);p=q
  for i in range(p.deg(),-1,-1):
   print(i,str(p.coeff(i))[:150])
