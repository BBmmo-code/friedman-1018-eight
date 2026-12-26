"""Exact proof checks for the low branch. Requires python-flint 0.9.0."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / '_lib'))
from flint import fmpz_mat, fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(('e', 'g', 'N'))
e, g, N = ring.gens()
zero, one = ring.constant(0), ring.constant(1)
W = e*g*N
S = (e*g)**2*(e-g)
k = e*g*(e-g)**2-N*(e**2-g**2-N)
K = W*(e-g)**2-N*k
n = S-e*W-g*k
A, B = S-k, e**2*g**3*k
symbols = {'e':(zero,e*W), 'g':(zero,g*W), 'w':(zero,N*W), 'k':(zero,k),
           'K':(zero,K), 'a':(one,zero), 'I':(g-1,g*W-n),
           'Y':(e-1,g*W-n-(g+1)*k)}

@lru_cache(None)
def word(s):
    if not s:
        return zero, one
    p, q = word(s[:-1])
    a, b = symbols[s[-1]]
    return p*b+q*a+A*p*a, q*b-B*p*a

def endpoints(row, steps):
    d = max(map(len, row))
    p, q = zero, zero
    for key, factor in row.items():
        assert type(factor) == int
        u, v = word(key)
        scale = factor*W**(d-len(key))
        p += u*scale
        q += v*scale
    u, v = zero, W**d
    a, b = symbols['I']
    p, q, v, a, b, aa, bb = [s.compose(e+g,g,N) for s in (p,q,v,a,b,A,B)]
    assert type(steps) == int and steps >= 0
    H, J = aa*a+b, a*bb
    for _ in range(steps):
        p, q = b*p-a*q, H*q+J*p
        u, v = b*u-a*v, H*v+J*u
    return q, 2*q+aa*p, v-q, 2*(v-q)+aa*(u-p)

cones = {
    'A0':'010 011 111', 'A1':'010 110 111', 'A2':'110 111 211',
    'B0':'011 012 112', 'B1':'011 111 112', 'B2':'111 112 211', 'B3':'112 211 312',
    'C0':'012 013 113', 'C1':'012 112 113', 'C2':'112 113 312', 'C3':'113 312 413',
    'D0':'013 113 001', 'D1':'113 413 103', 'D2':'413 103 101',
    'D3':'113 103 114', 'D4':'103 114 105', 'D5':'114 105 001',
}

def parameters(key):
    name, R, T, H, *limit = key.split('_')
    if name.startswith('X'):
        assert len(name) == 7 and len(limit) == 1
        labels = ('100',name[1:4],name[4:])
        Q = Fraction(limit[0].replace('d','/'))
        assert Q > 1
    else:
        assert not limit
        labels = cones[name].split()
        Q = None
    rays = [tuple(map(int,r)) for r in labels]
    origin = tuple(map(int,(R,T,H)))
    assert min(origin)>0
    return origin, rays, Q

def lower_bound(f, origin, rays, caps):
    R,T,H = origin
    (a,b,c),(d,l,m),(p,q,r) = rays
    terms = {}
    for (i,j,k),v in f.terms():
        x,y,z = int(i), int(i+j), int(i+j+k)
        key = (a*x+b*y+c*z, d*x+l*y+m*z, p*x+q*y+r*z)
        terms[key] = int(v)*R**x*T**y*H**z
    assert len(terms) == len(f) and terms
    A,B,C = map(max,zip(*terms))
    D,E,F = caps
    assert all(type(v)==int and v>0 for v in caps)
    out = defaultdict(int)
    for (i,j,k),v in terms.items():
        x,y,z = A-i,B-j,C-k
        if x<=D and y<=E and z<=F:
            out[x,y,z] += v
        elif v < 0:
            out[min(x,D),min(y,E),min(z,F)] += v
    return out

@lru_cache(None)
def shift(n,Q):
    if Q is None:
        return fmpz_mat([[comb(n-j,k) for j in range(n+1)] for k in range(n+1)])
    a,b = Q.numerator, Q.denominator
    return fmpz_mat([[sum(comb(j,i)*comb(n-j,k-i)*a**(n-i)*b**i
                    for i in range(min(k,j)+1)) for j in range(n+1)] for k in range(n+1)])

def positive(f, origin, rays, Q, caps):
    a,b,c = caps
    arr = [[[0]*(c+1) for _ in range(b+1)] for _ in range(a+1)]
    for (i,j,k),v in lower_bound(f,origin,rays,caps).items():
        arr[i][j][k] = v
    for n,m,l,limit in ((a,b,c,Q),(b,c,a,None),(c,a,b,None)):
        M = fmpz_mat([[v for row in mat for v in row] for mat in arr])
        z = (shift(n,limit)*M).tolist()
        arr = [[[z[k][(l+1)*i+j] for k in range(n+1)] for j in range(l+1)] for i in range(m+1)]
    assert all(x>=0 for mat in arr for row in mat for x in row)
    assert arr[0][0][0]>0
    if Q is not None:
        assert arr[a][0][0]>0

def verify(key, entry):
    origin, rays, Q = parameters(key)
    steps, caps, row = entry
    assert len(caps)==4
    for poly,limit in zip(endpoints(row,steps),caps):
        positive(poly,origin,rays,Q,limit)
    print(key, len(row), 'OK', flush=True)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    data = json.loads(Path(__file__).with_name('b2_proof.json').read_text('utf8'))
    for key in sys.argv[1:] or data:
        verify(key,data[key])
    print('verified',len(sys.argv[1:] or data),'charts')

