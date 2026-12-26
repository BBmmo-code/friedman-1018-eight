from n2_eff import *
from fractions import Fraction as Q
from math import lcm
def chart(f,mode):
    if mode=='A':
        M=[(int(i+j),int(2*i+j+k),int(i),int(c))for (i,j,k),c in f.terms()]
    else:
        M=[(int(3*i+j+2*k),int(2*i+j+k),int(i),int(c))for (i,j,k),c in f.terms()]
    a1,b1,c1,_=map(max,zip(*M))
    return {(a1-i,b1-j,c1-k):v for i,j,k,v in M}

def small(poly,sgn,box,caps):
    dims=list(map(max,zip(*poly)))
    p,q,r=[[n.numerator**i*n.denominator**(m-i)for i in range(m+1)]for m,n in zip(dims,box)]
    a0,b0,c0=caps
    out={}
    for (i,j,k),v in poly.items():
        v*=sgn
        if i>a0 or j>b0 or k>c0:
            if v>0:continue
            m=(min(i,a0),min(j,b0),min(k,c0))
        else:m=(i,j,k)
        out[m]=out.get(m,0)+p[i]*q[j]*r[k]*v
    return out
def bend(M,s):
    a,b=s.numerator,s.denominator
    d=max(k for i,j,k in M)
    B=[[comb(d-k,t)*a**t*b**(d-t) for t in range(d-k+1)]for k in range(d+1)]
    out={}
    for (i,j,k),v in M.items():
        for t,c in enumerate(B[k]):
            z=(i+t,j+t,k)
            out[z]=out.get(z,0)+v*c
    return out
@lru_cache(None)
def sub(n,L):
    a,b=L.numerator,L.denominator
    return fmpz_mat([[sum(comb(j,h)*comb(n-j,i-h)*a**h*b**(n-h) for h in range(min(i,j)+1))
                      for j in range(n+1)]for i in range(n+1)])
def positive(M,L=Q(0),extra=(0,0,0)):
    a0,b0,c0=[u+e for u,e in zip(map(max,zip(*M)),extra)]
    t=[[0]*((b0+1)*(c0+1))for _ in range(a0+1)]
    for (i,j,k),v in M.items():t[i][j*(c0+1)+k]=v
    G=shift(a0)*fmpz_mat(t)
    R=shift(b0)
    S=sub(c0,L).transpose()
    for i,row in enumerate(G.tolist()):
        Y=R*fmpz_mat(b0+1,c0+1,row)*S
        if min(Y.entries())<0 or (not i and (Y[0,0]<=0 or (L and Y[0,c0]<=0))):
            return False,(i,next(((j,k)for j in range(b0+1)for k in range(c0+1)if Y[j,k]<0),None))
    return True,None
def ok(p,sgn,box,caps,kind='B',low=Q(0),extra=(0,0,0)):
    smallp=small(p,sgn,box,caps)
    if kind=='S':smallp=bend(smallp,Q(5,2)*box[0]*box[1])
    return positive(smallp,low/box[2],extra)
