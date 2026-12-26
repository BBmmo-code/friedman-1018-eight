"""Exact coverage in log coordinates. All affine offsets are logs of rationals."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod
from pathlib import Path
import json
from b2_verify import parameters

def cross(a,b):
    x,y,z=a
    p,q,r=b
    return y*r-z*q, z*p-x*r, x*q-y*p

def facets(key):
    origin,rays,L=parameters(key)
    for i in range(3):
        h=cross(rays[(i+1)%3],rays[(i+2)%3])
        det=sum(a*b for a,b in zip(rays[i],h))
        assert det
        if det<0:
            h=tuple(-z for z in h)
            det=-det
        rhs=prod(Q(a)**b for a,b in zip(origin,h))
        yield h,rhs
        if i==0 and L is not None:
            yield tuple(-z for z in h),1/(rhs*L**det)

def simplify(conditions):
    # Strict inequality h.log(point) > log(q), discard weaker parallels.
    best={}
    for h,q in conditions:
        g=gcd(*h)
        if not g:
            if q>=1:
                return None
            continue
        k=tuple(z//g for z in h)
        if k not in best or q**best[k][2]>best[k][1]**g:
            best[k]=h,q,g
    return tuple((h,q)for h,q,g in best.values())

def eliminate(rows,j):
    for h,q in rows:
        if not h[j]:
            yield h[:j]+h[j+1:],q
        if h[j]<=0:
            continue
        for k,r in rows:
            if k[j]>=0:
                continue
            g=gcd(h[j],k[j])
            a,b=-k[j]//g,h[j]//g
            z=tuple(a*x+b*y for x,y in zip(h,k))
            assert z[j]==0
            yield z[:j]+z[j+1:],q**a*r**b

def feasible(rows):
    rows=simplify(rows)
    while rows:
        def cost(j):
            return sum(h[j]>0 for h,q in rows)*sum(h[j]<0 for h,q in rows)
        j=min(range(len(rows[0][0])),key=cost)
        rows=simplify(eliminate(rows,j))
    return rows is not None

def subtract(cell,chart):
    if not feasible(cell+chart):
        yield cell
        return
    for h,q in chart:
        part=cell+((tuple(-v for v in h),1/q),)
        if feasible(part):
            yield simplify(part)
            cell=simplify(cell+((h,q),))

def cover(keys):
    # Full-dimensional complements only. A finite union of closed charts is closed.
    cells=[(((1,0,0),Q(2)),((0,1,0),Q(2)),((0,0,1),Q(100)),
            ((0,1,1),Q(10000)),((-1,1,1),Q(100)))]
    for key in keys:
        chart=tuple(facets(key))
        cells=[part for cell in cells for part in subtract(cell,chart)]
        print(key,len(cells),flush=True)
    print('open cells left',len(cells))
    assert not cells,cells[:1]

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    cover(json.loads(Path(__file__).with_name('b2_proof.json').read_text('utf8')))

