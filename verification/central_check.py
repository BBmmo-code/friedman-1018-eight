"""Verify the middle e/g range by formal integer arithmetic (standard library only)."""
import json
from fractions import Fraction as F
from functools import lru_cache
from math import comb, lcm
from pathlib import Path
from factors_poly import Poly, a as e, x as g, L as w

# Coordinates are e,g,w=N. The indeterminate z=a*T satisfies z^2=A*z-B.
T=e*g*w
S=(e*g)**2*(e-g)
K=w*w*(e**2-g**2-w)
k=e*g*(e-g)**2-w*(e**2-g**2-w)
R=g**3*e*(e-g)-w*g*(g*g+w)
A=S-k
B=e*e*g**3*k
one=Poly(1)
vs={'e':(0,e*T),'g':(0,g*T),'w':(0,w*T),'k':(0,k),'K':(0,K),
    'a':(one,Poly(0)),'I':(g-1,g*T-R),'Y':(e-1,g*T-R-(g+1)*k)}

@lru_cache(None)
def mon(s):
    if not s:
        return Poly(0),one
    h,j=mon(s[:-1])
    u,v=vs[s[-1]]
    return h*(v+u*A)+u*j, v*j-B*h*u


def norms(row):
    d=max(map(len,row))
    P,Q=Poly(0),Poly(0)
    for word,c in row.items():
        assert type(c)==int
        p,q=mon(word)
        t=T**(d-len(word))*c
        P+=p*t
        Q+=q*t
    Z=Q*(Q+A*P)+B*P**2
    delta=(2*Q+A*P)*T**d
    return Z+T**(2*d)+delta, Z+T**(2*d)-delta, Z


def matrix(degree,limits):
    l,r=limits
    left=F(l)
    if r is None:
        a,b,c,d=left.numerator,left.denominator,left.denominator,0
    else:
        right=F(r)
        c=d=lcm(left.denominator,right.denominator)
        a,b=int(c*left),int(d*right)
    # (a+b*s)^i * (c+d*s)^(degree-i)
    table=[]
    for i in range(degree+1):
        vals=[0]*(degree+1)
        for j in range(i+1):
            x=comb(i,j)*a**(i-j)*b**j
            for h in range(degree-i+1 if d else 1):
                vals[j+h]+=x*comb(degree-i,h)*c**(degree-i-h)*d**h
        table.append([(k,v) for k,v in enumerate(vals) if v])
    return table


def transform(p,limits):
    high=max(i for i,j,k in p)
    mat=matrix(high,limits)
    # Transform the first coordinate, then rotate the three axes.
    z={}
    for (i,j,k),x in p.items():
        for m,y in mat[i]:
            key=(j,k,m)
            z[key]=z.get(key,0)+x*y
    return {k:v for k,v in z.items() if v},high


def sign(poly,mode,box):
    # e=r*g, g=p^a*t^b, w=p^c*t^d. Remove common monomials before translation only.
    a,b,c,d={'low':(1,2,0,1),'mid':(0,2,1,1),'ring':(0,1,1,1)}[mode]
    p={(i,a*(i+j)+c*n,b*(i+j)+d*n):val for (i,j,n),val in poly.items()}
    assert len(p)==len(poly)
    u,v,z=map(min,zip(*p))
    p={(i-u,j-v,k-z):val for (i,j,k),val in p.items()}
    corners=[()]
    for limits in box:
        p,deg=transform(p,limits)
        ends=(0,deg) if limits[1] is not None else (0,)
        corners=[h+(s,) for h in corners for s in ends]
    assert all(p.get(key) for key in corners)
    assert min(p.values())>0 or max(p.values())<0
    return len(p) if min(p.values())>0 else -len(p)


def run():
    rows=json.loads(Path(__file__).with_name('central.json').read_text('utf8'))
    regions=[
        ('low',(1,None),(101,None)),
        ('mid',(1,2),(100,None)),
        ('mid',(2,3),(100,None)),
        ('mid',(3,6),(100,None)),
        ('mid',(6,12),(100,None)),
    ]
    assert len(rows)==len(regions)
    for index,(row,(mode,p,t)) in enumerate(zip(rows,regions)):
        plus,minus,zero=norms(row)
        box=((F(3,2),3),p,t)
        pos,neg=sign(plus,mode,box),sign(minus,mode,box)
        assert pos*neg<0
        if index==4:
            vals=[sign(zero,mode,(x,y,t)) for x in [(F(3,2),2),(2,3)] for y in [(6,9),(9,12)]]
        else:
            vals=[sign(zero,mode,box)]
        print(index+1,len(row),pos,neg,vals,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions are required. Run without -O.')
    run()
