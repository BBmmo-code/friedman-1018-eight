"""Companion certificates for two more intervals. Use Python without -O."""
from collections import defaultdict
from math import comb
from central_check import F,Path,json,norms,transform,sign


def lower_bound(poly,degree,p0,t0,chart,sign):
    a,b,c,d=chart
    h={(i,a*(i+j)+c*k,b*(i+j)+d*k):v for (i,j,k),v in poly.items()}
    assert len(h)==len(poly)
    lo=min(i for i,j,k in h)
    h={(i-lo,j,k):sign*v for (i,j,k),v in h.items()}
    # First substitute r=(3/2+3s)/(1+s). Remaining axes are p,t,s.
    h,n=transform(h,(F(3,2),3))
    top_p=max(j for j,k,i in h)
    top_t=max(k for j,k,i in h)
    L,M=degree,degree//2
    # Replace p,t by p0/u,t0/v; multiply by u^top_p v^top_t
    # and positive common denominators. Bound negative tails on [0,1]^2.
    q=defaultdict(int)
    for (j,k,i),val in h.items():
        w=val*p0**j*t0.numerator**k*t0.denominator**(top_t-k)
        j,k=top_p-j,top_t-k
        if j<=L and k<=M:
            q[i,j,k]+=w
        elif w<0:
            q[i,min(j,L),min(k,M)]+=w
    # Substitute u=1/(1+x), v=1/(1+y) and clear denominators.
    tmp=defaultdict(int)
    for (i,j,k),val in q.items():
        for b0 in range(L-j+1):
            tmp[i,b0,k]+=val*comb(L-j,b0)
    final=defaultdict(int)
    for (i,b0,k),val in tmp.items():
        for c0 in range(M-k+1):
            final[i,b0,c0]+=val*comb(M-k,c0)
    assert len(final)==(n+1)*(L+1)*(M+1)
    assert min(final.values())>0
    return sign*len(final)


def run():
    rows=json.loads(Path(__file__).with_name("central_extra.json").read_text("utf8"))
    regions=[
        ((6,2,4,1),12,F(1,8),(12,12,40),(1,-1,-1)),
        ((12,3,9,2),2,F(1),(20,20,20),(-1,1,1)),
        ((4,1,3,1),5,F(1),(12,12,12),(1,-1,-1)),
    ]
    assert len(rows)==len(regions)+1
    for idx,(row,(chart,p0,t0,degs,signs)) in enumerate(zip(rows,regions)):
        out=[lower_bound(poly,deg,p0,t0,chart,sgn)
             for poly,deg,sgn in zip(norms(row),degs,signs)]
        assert out[0]*out[1]<0 and out[2]!=0
        print(idx+6,len(row),out,flush=True)
    box=((F(3,2),3),(F(1,5),F(10,29)),(10000,None))
    counts=[sign(poly,'ring',box) for poly in norms(rows[-1])]
    assert counts[0]*counts[1]<0 and counts[2]!=0
    print(9,len(rows[-1]),counts,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run()
