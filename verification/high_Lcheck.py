"""Integral norm certificates for a < g < d. See high_L.md."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent / '_lib'))
from flint import fmpz_mpoly_ctx
from functools import lru_cache
import json
ctx=fmpz_mpoly_ctx.get(('a','x','L'))
a,x,L=ctx.gens()
one=ctx.constant(1)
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
z={'a':(0*one,a),'x':(0*one,x),'L':(0*one,L),'K':K,'W':W,'C':C0,'h':h,'Q':(U-R,V-S)}
@lru_cache(None)
def mon(n):
 if not n:return 0*one,one
 return mul(z[n[0]],mon(n[1:]))
def w(n):return sum(2 if c=='Q' else int(c in 'KWCh') for c in n)
def norm(row):
 m=max(map(w,row));q=max(n.count('Q') for n in row);F=A**m*a**q
 P=0*one;T=0*one
 for n,c in row.items():
    p,t=mon(n)
    sc=c*A**(m-w(n))*a**(q-n.count('Q'))
    P+=p*sc;T+=t*sc
 Z=T*(T+B*P)-H*P*P
 return Z,F*T,F*B*P
def top(f):
    D=f.degrees()[0]
    t=max(i+j for i,j,k in f.monoms())
    return (D,t),ctx.from_dict({(t-i-j,D-i,k):c for (i,j,k),c in f.terms() if i+j==t})

def run():
 rows=json.loads(Path(__file__).with_name('high_L.json').read_text('utf8'))
 assert len(rows)==3
 parts=[]
 for j,row in enumerate(rows):
    assert all(type(c)==int for c in row.values())
    q=norm(row)
    (d,Z),(e,T),(f,R)=map(top,q)
    assert d==(46,78) and e==f==(46,79)
    assert not T+R
    scalar=[319706675005370,-97240902298960,347654746988380][j]
    assert T==scalar*(x+1)**6*(L+1)**10
    factor=(x+1)*(L+1)**7
    assert not Z%factor
    parts.append(Z//factor)
    assert parts[-1].degrees()[1:]==(10,9)
    for f0 in (*q,parts[-1]):
        assert sum(abs(int(c)) for c in f0.coeffs())<10**100
    for form,m in zip(q,(15,10,10)):
        assert all(i+k<=46+m for i,j0,k in form.monoms())
    print(j+1,len(row),d,e,scalar,flush=True)
    if j==1:
        for form,t,m,v in zip(q,[78,79,79],[15,10,10],[368569665276899286043245908800,scalar,-scalar]):
            head=0*one
            for (i,u,k),val in form.terms():
                assert k+i<=m+46
                if k+i==m+46 and i+u==t:head+=val*x**(46-i)
            assert head==v
 S=parts[0].resultant(parts[1],'x')
 T=parts[0].resultant(parts[2],'x')
 G=S.gcd(T)
 assert S.degrees()[2]==148 and T.degrees()[2]==147
 assert G==G.leading_coefficient()*L**2*(L+1)**68
 print('resultants: 148,147; primitive gcd L^2 (L+1)^68; simultaneous heads OK')
if __name__=='__main__':
 if not __debug__:raise SystemExit("Use assertions.")
 run()


