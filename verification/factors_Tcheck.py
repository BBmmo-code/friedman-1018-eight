from factors_T import *
def plug(p,a0,x0,L0):
 powers=[]
 for i,z in enumerate([a0,x0,L0]):
  table=[Poly(1)]
  for _ in range(p.deg(i)):table.append(table[-1]*z)
  powers.append(table)
 out=defaultdict(int)
 for (i,j,k),v in p.items():
  prod=powers[0][i]*powers[1][j]*powers[2][k]
  for e,w in prod.items():out[e]+=v*w
 return Poly(out)
def stats(p):
 z=[(k,v) for k,v in p.items() if v<0]
 y=[(k,v) for k,v in p.items() if v>0]
 print(len(z),len(y),str(dict(sorted((min(z,y,key=len)),reverse=True)[:4]))[:160],p.get((0,0,0)))
if __name__=='__main__':
 for j in [0,1]:
  p,t=divmod(test(j),g);assert not t
  for D in [1,0]:
   p1=plug(p,a+(x+2)*L+D,x,L)
   p2=plug(p1,a,x,x*x+L)
   print(j,D)
   stats(p2)
   stats(plug(p2,a,x+L+1,L+1))
   stats(plug(p2,a,x+1,L+1))
