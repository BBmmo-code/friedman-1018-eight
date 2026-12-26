"""Exact integer and polynomial checks on domains for a < g < d."""
from high_Lcheck import norm,mon,w,one,a,x,L,ctx,Path,json,A,B,H
from math import comb
from flint import fmpz_mat
from functools import lru_cache
def expand(row):
    assert all(type(c)==int and set(s)<=set('axLKWChQ') for s,c in row.items())
    m=max(map(w,row))
    q=max(s.count('Q') for s in row)
    D=A**m*a**q
    groups={}
    for n,c in row.items():
        s=''.join(l for l in n if l not in 'axL')
        d=(n.count('a'),n.count('x'),n.count('L'))
        part=groups.setdefault(s,{})
        part[d]=part.get(d,0)+c
    pieces={}
    for s,h in groups.items():
        u,v=mon(s)
        k=w(s),s.count('Q')
        p,t=pieces.get(k,(0*one,0*one))
        f=ctx.from_dict(h)
        pieces[k]=p+f*u,t+f*v
    P=0*one;T=0*one
    for (i,j),(p,t) in pieces.items():
        g=A**(m-i)*a**(q-j)
        P+=p*g
        T+=t*g
    Z=T*(T+B*P)-H*P**2
    U=D*T
    return U,-D*B*P,Z,U-Z

@lru_cache(None)
def shift(n):
    return fmpz_mat([[comb(n-j,i) for j in range(n+1)] for i in range(n+1)])

def fixed(polys,b,sgn=0):
    bad=[]
    for f in polys:
        vals=f.compose(a,x,b*one)
        items=[(int(i+j),int(i),int(c)) for (i,j,_),c in vals.terms()]
        k=max(i for i,j,c in items)
        n=max(j for i,j,c in items)
        tab=[[0]*(n+1) for _ in range(k+1)]
        for i,j,c in items:
            tab[k-i][n-j]=c*201**i*b**j
        M=shift(k)*fmpz_mat(tab)*shift(n).transpose()
        if not sgn:sgn=1 if M[0,0]>0 else -1
        bad.append(min(sgn*c for c in M.entries())<0 or sgn*M[0,0]<=0)
    return 0 if any(bad) else sgn
