"""Exact polynomial checks for x>=25, L>=16*x^2 and a>=x^2*L."""
from b3_norm import expand
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from pathlib import Path
from flint import fmpz_mat
import json,sys

def cover(charts):
    assert charts['T5'][0]==[2220000000,25,8880]
    for key,product,minimum in [('M',25,Q(1)),('T',16,Q(1))]:
        corners=[]
        for label,(origin,sign,caps,poly) in charts.items():
            assert label[0] in 'MT'
            if label[0]!=key or label=='T5':continue
            a,x,L=origin
            assert all(type(t)==int and t>0 for t in origin)
            if key=='M':
                assert L<=16*x*x
                v=Q(a,x*x*L)
                corners.append((x/v,v))
            else:
                assert x<=25
                y=Q(a,x**3*L)
                corners.append((y,Q(L,x*x)/y))
        corners.sort()
        assert corners[0][0]<=1 and corners[-1][1]<=minimum
        for (_,b),(c,_) in zip(corners,corners[1:]):
            assert b*c<=product
        print(key,'coverage',corners,flush=True)

def lower_bound(f,origin,rays,caps):
    R,T,H=origin
    (a,b,c),(d,e,g),(h,l,m)=rays
    terms={}
    for (i,j,k),v in f.terms():
        x,y,z=int(i),int(j),int(k)
        key=(a*x+b*y+c*z,d*x+e*y+g*z,h*x+l*y+m*z)
        terms[key]=int(v)*R**x*T**y*H**z
    assert len(terms)==len(f) and terms
    M,N,O=map(max,zip(*terms))
    D,E,F=caps
    assert all(type(t)==int and t>0 for t in caps)
    out={}
    for (i,j,k),v in terms.items():
        p,q,r=M-i,N-j,O-k
        if p>D or q>E or r>F:
            if v>0:continue
            p,q,r=min(p,D),min(q,E),min(r,F)
        key=(p,q,r)
        out[key]=out.get(key,0)+v
    return out

@lru_cache(None)
def shift(n,low=Q(0)):
    a,b=low.numerator,low.denominator
    return fmpz_mat([[sum(comb(j,h)*comb(n-j,i-h)*a**h*b**(n-h)
                           for h in range(min(i,j)+1)) for j in range(n+1)]for i in range(n+1)])

def positive(table,low):
    a,b,c=map(max,zip(*table))
    rows=[[0]*((b+1)*(c+1)) for _ in range(a+1)]
    for (i,j,k),v in table.items():
        rows[i][j*(c+1)+k]=v
    M=shift(a)*fmpz_mat(rows)
    for i,row in enumerate(M.tolist()):
        Z=shift(b)*fmpz_mat(b+1,c+1,row)*shift(c,low).transpose()
        assert min(Z.entries())>=0
        if i==0:assert Z[0,0]>0 and (not low or Z[0,c]>0)

def verify(label,chart):
    origin,sign,caps,row=chart
    assert sign in (1,-1)
    rays=[(1,0,1),(4,1,2)if label.startswith('M')else (2,0,1),(5,1,2)]
    low=Q(0)
    if label=="T5":
        rays=rays[1:]+rays[:1]
        low=Q(111,125)
    for f in expand(row):
        positive(lower_bound(sign*f,origin,rays,caps),low)
    print(label,len(row),'OK',flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Use assertions.')
    charts=json.loads(Path(__file__).with_name('b3_large.json').read_text())
    cover(charts)
    for label,chart in charts.items():
        verify(label,chart)
    print('verified',len(charts),'charts')

