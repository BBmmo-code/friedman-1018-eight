"""Verify a<d<g, z>=10, T>=2 and y>=max(z,T), using the positive quadratic root."""
from b3_norm import expand
from b3_large_check import lower_bound, shift
from b2_cover import cross,subtract
from flint import fmpz_mat
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
import json,sys

def facets(entry):
    origin,rays,low,_,_,_=entry
    assert len(origin)==len(rays)==len(low)==3
    assert all(type(t)==int and t>0 for t in origin)
    assert all(len(r)==3 and all(type(t)==int for t in r) for r in rays)
    for i in range(3):
        h=cross(rays[(i+1)%3],rays[(i+2)%3])
        det=sum(a*b for a,b in zip(rays[i],h))
        assert det
        if det<0:
            h=tuple(-v for v in h)
            det=-det
        bound=prod(Q(a)**b for a,b in zip(origin,h))
        yield h,bound
        q=Q(low[i])
        assert 0<=q<1
        if q:
            yield tuple(-v for v in h),q**det/bound

def cover(data,verbose=False):
    cells=[(((1,0,-1),Q(10)),((-1,1,1),Q(2)),((0,-1,1),Q(1)),((2,-2,-1),Q(1)))]
    for key,entry in data.items():
        chart=tuple(facets(entry))
        cells=[part for cell in cells for part in subtract(cell,chart)]
        if verbose:print(key,len(cells),flush=True)
    print('open cells left',len(cells),flush=True)
    assert not cells,cells[:2]

def positive(table,low):
    a,b,c=map(max,zip(*table))
    rows=[[0]*((b+1)*(c+1)) for _ in range(a+1)]
    for (i,j,k),v in table.items():rows[i][j*(c+1)+k]=v
    r,s,t=map(Q,low)
    M=shift(a,r)*fmpz_mat(rows)
    left,right=shift(b,s),shift(c,t).transpose()
    for i,row in enumerate(M.tolist()):
        J=left*fmpz_mat(b+1,c+1,row)*right
        assert min(J.entries())>=0
        if i==0 or (r and i==a):
            for j,k in product((0,b)if s else (0,),(0,c)if t else (0,)):
                assert J[j,k]>0

def verify(key,entry):
    origin,rays,low,caps,sign,row=entry
    assert sign in (1,-1)
    for f in expand(row):
        positive(lower_bound(sign*f,origin,rays,caps),low)
    print(key,len(row),'OK',flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Use assertions.')
    data=json.loads(Path(__file__).with_name('b4_proof.json').read_text())
    cover(data)
    for key,entry in data.items():verify(key,entry)
    print('verified',len(data),'charts')

