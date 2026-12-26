"""Exact sign tests on monomial regions for a<d<g (see u2_大余量.md)."""
from u2_normfast import expand
from flint import fmpz_mat
from math import comb
from functools import lru_cache
from pathlib import Path
import json

@lru_cache(None)
def transform(n,h):
    # Substitute s=(1/h+t)/(1+t) if h>0, and s=t/(1+t) otherwise.
    # Multiply by max(1,h)^n*(1+t)^n.
    if h==0:
        return fmpz_mat([[comb(n-j,i-j) if i>=j else 0 for j in range(n+1)] for i in range(n+1)])
    return fmpz_mat([[sum(comb(j,k)*comb(n-j,i-k)*h**(k+n-j) for k in range(i+1)) for j in range(n+1)] for i in range(n+1)])

def positive(f,rays,base,limits,sign,caps=None):
    P={}
    w,u,v=[[b**i for i in range(int(n)+1)] for b,n in zip(base,f.degrees())]
    (a,b,c),(d,e,g),(h,j,k)=rays
    for (i,l,o),z in f.terms():
        i,l,o=map(int,(i,l,o))
        m=i*a+l*b+o*c,i*d+l*e+o*g,i*h+l*j+o*k
        assert m not in P
        P[m]=sign*int(z)*w[i]*u[l]*v[o]
    m,n,p=map(max,zip(*P))
    A,B,C=(t-min(u) for t,u in zip((m,n,p),zip(*P)))
    if caps:
        A,B,C=map(min,zip((A,B,C),caps))
    values=[[0]*((B+1)*(C+1)) for _ in range(A+1)]
    for (i,l,o),z in P.items():
        i,l,o=m-i,n-l,p-o
        if i>A or l>B or o>C:
            if z>0:
                continue
            i,l,o=min(i,A),min(l,B),min(o,C)
        values[i][l*(C+1)+o]+=z
    R,S,T=[transform(t,h0) for t,h0 in zip((A,B,C),limits)]
    data=(R*fmpz_mat(values)).tolist()
    for i,row in enumerate(data):
        Z=S*fmpz_mat(B+1,C+1,row)*T.transpose()
        assert min(Z.entries())>=0
        if i==A or (i==0 and limits[0]):
            for j in ([0,B] if limits[1] else [B]):
                for k in ([0,C] if limits[2] else [C]):
                    assert Z[j,k]>0
    return A,B,C

def check(name,charts,caps=None):
    entries=json.loads(Path(__file__).with_name(name+'.json').read_text(encoding='utf-8'))
    assert set(entries)==set(charts)
    for tag,(r,base,limits,sign) in charts.items():
        rays=[tuple(map(int,s)) for s in r.split('-')]
        row=entries[tag]
        sizes=[positive(F,rays,base,limits,sign,caps) for F in expand(row)]
        print(tag,len(row),sign,sizes,'positive',flush=True)

large={
 'A1':('011-111-121',(150,1500,150),(0,0,0),-1),
 'A2':('011-121-010',(300,6000,300),(0,0,15),1),
 'A3':('011-121-010',(300,90000,300),(0,0,100),-1),
 'A4':('011-121-252',(300,9000000,300),(0,0,0),1),
}
if __name__=='__main__':
    check('u2_eff',large)


