from n2_sign import *
def trans(f,mode):
    vals=[]
    for (i,j,k),v in f.terms():
        u,b,c=int(i+k),int(3*i+j+2*k),int(i)
        if mode[0]=='U':m=(u,b,c)
        if mode[0]=='T':m=(u,b+c,b)
        if mode[0]=='M':m=(u,b,b+c)
        if mode[0]=='D':m=(u,2*b+c,b+c)
        if mode[0]=='E':m=(u,2*b+c,b)
        vals.append((*m,int(v)))
    i,j,k,_=map(max,zip(*vals))
    return {(i-l,j-n,k-r):v for l,n,r,v in vals}
def change(M,s):
    a,b=s.numerator,s.denominator
    d=max(k for i,j,k in M)
    B=[[comb(d-k,t)*a**t*b**(d-t) for t in range(d-k+1)]for k in range(d+1)]
    out={}
    for (i,j,k),v in M.items():
        for t,c in enumerate(B[k]):
            z=(i,j+t,k)
            out[z]=out.get(z,0)+v*c
    return out
def pos(M,lo,extra=(0,0,0)):
    a0,b0,c0=[u+e for u,e in zip(map(max,zip(*M)),extra)]
    t=[[0]*((b0+1)*(c0+1))for _ in range(a0+1)]
    for (i,j,k),v in M.items():t[i][j*(c0+1)+k]=v
    G=sub(a0,lo[0])*fmpz_mat(t)
    R=sub(b0,lo[1])
    S=sub(c0,lo[2]).transpose()
    for i,row in enumerate(G.tolist()):
        Y=R*fmpz_mat(b0+1,c0+1,row)*S
        if min(Y.entries())<0:return False,(i,next((j,k)for j in range(b0+1)for k in range(c0+1)if Y[j,k]<0))
        if i==0 or (lo[0] and i==a0):
            for j in ([0,b0]if lo[1] else[0]):
                for k in ([0,c0]if lo[2]else[0]):
                    if Y[j,k]<=0:return False,(i,(j,k))
    return True,None
def trial(poly,sign,mode,b,c,r,l,lo,caps,extra=(0,0,0)):
    box=(1/Q(l),1/Q(r),1/Q(b))
    lowers=Q(l)*Q(lo),Q(0),Q(b)/Q(c) if c else Q(0)
    p=small(poly,sign,box,caps)
    if mode=='Us':p=change(p,Q(5,2)/Q(r))
    return pos(p,lowers,extra)
