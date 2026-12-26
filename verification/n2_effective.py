"""Verify all new checks for a < g < d and 1 <= L < x^2."""
from n2_sign import Q,expand,fixed,chart,ok,ctx,Path,json,one,a,x,L,A,B
from high_Lcheck import r,g,C

def boundary():
    U=x+1+a*(a+x+1)
    V=r+L*g
    R=A*U**2-B*U*V-C*V**2
    P=R.compose((x+2+a)*L,x,L).compose(a,x+14,L+x+14)
    m=int(P.degrees()[0])
    # a temporarily denotes h/(2+2h); clear (2+2h)^m.
    F=sum((c*a**int(i)*(2*(1+a))**(m-int(i))*x**int(j)*L**int(k)
           for (i,j,k),c in P.terms()),0*one)
    assert m==6 and len(F)==588 and min(F.coeffs())>0
    p=ctx.from_dict({(i,j,k):c for (i,j,k),c in F.terms() if j==0 and k==0})
    assert p.degrees()[0]==m and p.subs({'a':0})
    print('Boundary R positive, including both endpoints:',len(F),'coefficients',flush=True)

# For A the box maxima are (p,1/q,h); for B and S, (1/p,1/q,1).
tables={
    'A1':('A',1,100,1,0,-1),
    'A2':('A',Q(1,2),50,1,0,1),
    'A3':('A',Q(1,4),20,Q(1,2),0,-1),
    'A4':('A',Q(1,4),20,1,Q(1,2),-1),
    'A5':('A',Q(1,10),10,Q(1,2),0,-1),
    'A6':('A',Q(1,10),10,1,Q(1,2),1),
    'B1':('B',1,50,1,0,1),
    'B2':('B',2,12,1,0,1),
    'B3':('B',4,3,1,0,-1),
    'B4':('B',8,2,1,0,-1),
    'B5':('S',10,1,1,0,-1)
}
small={'F1':(1,3,-1),'F2':(4,6,1),'F3':(7,9,-1)}

def check():
    rows=json.loads(Path(__file__).with_name('n2_effective.json').read_text('utf8'))
    assert set(rows)==set(tables)|set(small)
    boundary()
    for key,row in rows.items():
        forms=expand(row)
        if key in small:
            lo,hi,s=small[key]
            for b in range(lo,hi+1):
                assert fixed(forms,b,s)==s,(key,b)
        else:
            mode,p,q,h,low,s=tables[key]
            box=(Q(p) if mode=='A' else 1/Q(p),1/Q(q),Q(h))
            caps=(35,15,16) if mode=='A' else (20,20,22)
            for k,f in enumerate(forms):
                flag,pos=ok(chart(f,mode),s,box,caps,mode,Q(low))
                assert flag,(key,k,pos)
        print(key,len(row),s,'OK',flush=True)
    print('All 14 tables verified.')

if __name__=='__main__':
    if not __debug__:raise SystemExit("Use assertions.")
    check()
