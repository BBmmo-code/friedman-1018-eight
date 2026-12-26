from high_Lcheck import a,x,L,r,g,ctx,A,B,C,H,one
from functools import lru_cache
zero=ctx.constant(0)
def mul(f,h):
    out=[zero]*(len(f)+len(h)-1)
    for i,p in enumerate(f):
        for j,q in enumerate(h):out[i+j]+=p*q
    return out
K=(-a*(a+x+1),r+L*g)
W=((a+1)*K[0]+a,(a+1)*K[1]-r)
C0=(x*K[0],L-x*x+x*K[1])
h=(W[0]*(x+L)-a*L*K[0]+a*a,W[1]*(x+L)-a*L*K[1])
Q=[s-t for s,t in zip(mul(W,W),mul([k-w for k,w in zip(K,W)],h))]
Z={'K':K,'W':W,'C':C0,'h':h,'Q':Q}
@lru_cache(None)
def mon(n):
    if not n:return [one]
    return mul(Z[n[-1]],mon(n[:-1]))
def parts(row):
    q=max(key.count('Q') for key in row)
    groups={}
    for key,c in row.items():
        assert type(c)==int and set(key)<=set('axLKWChQ')
        word=''.join(s for s in key if s in Z)
        exp=key.count('a')+q-key.count('Q'),key.count('x'),key.count('L')
        part=groups.setdefault(word,{})
        part[exp]=part.get(exp,0)+c
    poly=[]
    for word,terms in groups.items():
        f=ctx.from_dict(terms)
        vals=mon(word)
        if len(poly)<len(vals):poly.extend([zero]*(len(vals)-len(poly)))
        for i,z in enumerate(vals):poly[i]+=z*f
    P=zero
    T=poly[-1]
    N=T*T
    D=one
    for c in poly[-2::-1]:
        D*=A
        p=P
        P=B*P+T
        T=H*p+c*D
        N=-C*N+c*(T+H*p+B*P)
    return P,T,N,D,a**q
def expand(row):
    P,T,N,D,G=parts(row)
    U=G*T
    return U,-G*B*P,N,U-N

