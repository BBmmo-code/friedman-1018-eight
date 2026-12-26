"""Fixed-x certificates for L >= x^2. Work in Z[a,L]."""
import json,sys
from functools import lru_cache
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent / '_lib'))
from flint import fmpz_mpoly_ctx
ring=fmpz_mpoly_ctx.get(('a','L'))
a,L=ring.gens()
one=ring.constant(1)
zero=ring.constant(0)
def endpoints(x,row):
    r=a*x+L;g=a+x+r
    M=L*g*(r+x)+a*x*r
    B=(a*(a+x)+L)*(r+x)*g+a*x*(r+a*g)-a*a*r-2*M
    A=M*g
    C=a*(a+x)*g
    H=A*C
    def mul(p,q):
        l,m=p;k,n=q
        return (l*n+m*k+B*(l*k),m*n+H*(l*k))
    K=(r+L*g,-A*a*(a+x+1))
    W=((a+1)*K[0]-r,(a+1)*K[1]+A*a)
    C0=(L-x*x+x*K[0],x*K[1])
    h=(W[0]*(x+L)-a*L*K[0],W[1]*(x+L)-a*L*K[1]+A*a*a)
    U,V=mul(W,W);R,S=mul((K[0]-W[0],K[1]-W[1]),h)
    z={'a':(zero,a),'L':(zero,L),'K':K,'W':W,'C':C0,'h':h,'Q':(U-R,V-S)}
    @lru_cache(None)
    def mon(n):
        if not n:return zero,one
        return mul(z[n[0]],mon(n[1:]))
    def w(n):return sum(2 if c=='Q' else int(c in 'KWCh') for c in n)
    m=max(map(w,row));q=max(n.count('Q') for n in row)
    D=A**m*a**q
    P=T=zero
    for n,c in row.items():
        assert type(c)==int
        p,t=mon(n)
        sc=c*A**(m-w(n))*a**(q-n.count('Q'))
        P+=p*sc;T+=t*sc
    R,S=-P,D-T
    while True:
        yield P,R
        P,T=B*P+T,H*P
        R,S=B*R+S,H*R

from math import comb
from flint import fmpz_mat
@lru_cache(128)
def binom(n):
    return fmpz_mat([[comb(j,i)for j in range(n+1)] for i in range(n+1)])
@lru_cache(128)
def interval(n,u,v):
    return fmpz_mat([[sum(comb(j,k)*u**(j-k)*v**k*comb(n-j,i-k) for k in range(max(0,i+j-n),min(i,j)+1))for j in range(n+1)]for i in range(n+1)])

def transform(poly,x,left,right):
    m=max(201,x*x+x+2)
    z={(int(i),int(j)):int(v)for (i,j),v in poly.terms()}
    D=max(i+j for i,j in z)
    if right:
        E=max(i for i,j in z)
        a=interval(E,left,right)
        mat=fmpz_mat(E+1,D+1)
        for (i,j),c in z.items():mat[i,i+j]=c*m**(i+j)
    else:
        assert left==(x+3)*m
        E=max(2*i+j for i,j in z)
        a=binom(E)
        mat=fmpz_mat(E+1,D+1)
        for (i,j),c in z.items():mat[2*i+j,i+j]=c*m**(i+j)*left**i
    out=a*mat*binom(D).transpose()
    return out
def valid(poly,x,left,right):
    M=transform(poly,x,left,right)
    return M[0,0]>0 and (not right or M[M.nrows()-1,0]>0) and all(v>=0 for v in M.entries())
def verify(x,charts):
    m=max(201,x*x+x+2)
    expected=x+2
    for left,right,start,row in charts:
        assert left==expected>0
        assert right>left or right==0 and left==(x+3)*m
        expected=right
        assert type(start)==int and start>=0
        gen=endpoints(x,row)
        for j in range(start):next(gen)
        for j in range(2):
            for p in next(gen):
                assert valid(p,x,left,right),(x,left,right,j)
    assert expected==0
    print(x,m,len(charts),'OK',flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Use assertions.')
    rows=json.loads(Path(__file__).with_name('b3_small.json').read_text())
    assert set(rows)==set(map(str,range(2,25)))
    for x in range(2,25):
        verify(x,rows[str(x)])
    print('verified',sum(map(len,rows.values())),'charts')
