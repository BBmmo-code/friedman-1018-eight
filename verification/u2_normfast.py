"""Integer norm by Horner recurrence. See u2_大余量.md."""
from high_Lcheck import ctx,a,x,L,one,r,g,A,B,C,H
from functools import lru_cache
zero=0*one
def add(f,b,sign=1):
    return tuple((f[i] if i<len(f) else zero)+sign*(b[i] if i<len(b) else zero) for i in range(max(len(f),len(b))))
def times(f,b):
    t=[zero]*(len(f)+len(b)-1)
    for i,s in enumerate(f):
        for j,u in enumerate(b):t[i+j]=t[i+j]+s*u
    return tuple(t)
K=(-a*(a+x+1),r+L*g)
W=add((a,-r),times((a+1,),K))
C0=add((zero,L-x*x),times((x,),K))
h=add((a*a,),add(times((x+L,),W),times((a*L,),K),-1))
Q=add(times(W,W),times(add(K,W,-1),h),-1)
z={'K':K,'W':W,'C':C0,'h':h,'Q':Q}
@lru_cache(None)
def mon(n):
    return times(mon(n[:-1]),z[n[-1]]) if n else (one,)
def expand(row):
    q=max(n.count('Q') for n in row)
    groups={}
    for n,c in row.items():
        assert type(c) is int and set(n)<=set('axLKWChQ')
        u=''.join(s for s in n if s not in 'axL')
        m=n.count('a')+q-n.count('Q'),n.count('x'),n.count('L')
        d=groups.setdefault(u,{})
        d[m]=d.get(m,0)+c
    coeff=()
    for n,f in groups.items():
        coeff=add(coeff,times((ctx.from_dict(f),),mon(n)))
    P,T,Z,D=zero,coeff[-1],coeff[-1]**2,one
    for c in reversed(coeff[:-1]):
        D=D*A
        P,t=B*P+T,H*P
        T=t+D*c
        Z=c*(T+t+B*P)-C*Z
    U=T*a**q
    return U,-B*P*a**q,Z,U-Z

