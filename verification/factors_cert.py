"""Exact certificates for L > x^2 when a < g < d, and for all x=1.
Run with Python 3, no nonstandard dependencies.
"""
from collections import defaultdict
from math import comb
from pathlib import Path
import json
from factors_poly import Poly, a, x, L, r, g, M, B, C
from factors_T import G, W, V, test
from factors_Tcheck import plug


def positive(p):
    assert p and min(p.values()) > 0 and p.get((0, 0, 0), 0) > 0
    return len(p)


def signs_large_L():
    # P_theta/g from the proof.  Replace a first, then L, then x.
    p0, r0 = divmod(test(0), g)
    p1, r1 = divmod(test(1), g)
    assert not r0 and not r1
    q = plug(p1, a+(x+2)*L+2, x, L)
    q = plug(q, a, x, x*x+L)
    n1 = positive(plug(q, a, x+1, L+1))
    q = plug(p0, a+(x+2)*L+2, x, L)
    q = plug(q, a, x, x*x+L)
    n2 = positive(-plug(q, a, x+L+1, L+1))
    n3 = positive(-plug(q, a, x+1, x+2))
    q = plug(p0, a+(x+3)*L*L, x, L)
    q = plug(q, a, x, x*x+x+2+L)
    n4 = positive(-plug(q, a, x+1, L))
    print('L > x^2 positive coefficient counts:', n1, n2, n3, n4, flush=True)


def shift_cone(p, lower=80):
    # a=s*L, L=(8*lower+s+v)/8, s=7+u.  Clear a common power of 8.
    z = defaultdict(int)
    N = max(i+k for i, j, k in p)
    for (i, j, k), c in p.items():
        assert not j
        n = i+k
        c *= 8**(N-n)
        for m in range(n+1):
            z[i, m] += c*comb(n, m)*(8*lower)**(n-m)
    y = defaultdict(int)
    for (i, j), c in z.items():
        for m in range(j+1):
            y[i+j-m, m] += c*comb(j, m)
    out = defaultdict(int)
    for (i, j), c in y.items():
        for m in range(i+1):
            out[m, 0, j] += c*comb(i, m)*7**(i-m)
    return Poly(out)


def pair_bounds():
    # t=d/r.  Write each variable as v+u*t and reduce using A*t^2=B1*t+C1.
    X = 1
    H = a+X
    R = a+L
    G0 = 2*a+L+1
    A = plug(M*g, a, Poly(1), L)
    B1 = plug(B-2*M, a, Poly(1), L)
    C1 = a*H*G0
    assert not plug(B+C-M, a, Poly(1), L)-C1*G0
    m = R+G0*L
    K0 = a*(a+2)
    lower = A*(K0+2)**2-B1*(K0+2)*m-C1*m*m
    # 4L <= a <= 7L. Substitute a=7p+4q and L=p+q.
    p = plug(lower, 7*a+4*L, Poly(0), a+L)
    assert p and min(p.values()) > 0 and any(i == 0 for i, j, k in p) and any(k == 0 for i, j, k in p)
    print('K < 2 comparison positive coefficient count:', len(p), flush=True)
    one = Poly(1)
    v = {'a': (a, 0), 'L': (L, 0), 'j': (0, L-1), 'd': (0, R),
         'K': (-K0, m), 'T': (plug(G, a, one, L), -plug(W, a, one, L))}
    rows = json.loads(Path(__file__).with_name('factors_pair_1.json').read_text('utf8'))
    assert len(rows) == 2
    memo = {'': [one]}
    def coeffs(word):
        if word not in memo:
            p = coeffs(word[:-1])
            h, u = v[word[-1]]
            q = [h*w for w in p]+[Poly(0)]
            if u:
                for i, w in enumerate(p):
                    q[i+1] += u*w
            else:
                q.pop()
            memo[word] = q
        return memo[word]
    polys = []
    for row in rows:
        z = [Poly(0) for _ in range(8)]
        for word, c in row.items():
            assert len(word) <= 7 and type(c) is int
            for i, p in enumerate(coeffs(word)):
                z[i] += c*p
        polys.append(z)
    out = []
    for idx, z in enumerate(polys):
        U, V0, D = z[-1], z[-2], one
        for p in z[-3::-1]:
            U, V0, D = B1*U+A*V0, C1*U+A*D*p, A*D
        N, rem = divmod(A*V0**2+B1*U*V0-C1*U**2, D)
        assert not rem
        sg = 1 if idx == 0 else -1
        matches = [positive(shift_cone(sg*t)) for t in (U, -V0, -A*V0+N, -A*V0-N)]
        print('Integer form', idx+1, 'counts:', matches, flush=True)
        out.append((U, V0))
    (u, v), (w, z) = out
    det, rem = divmod(u*z-v*w, D)
    assert not rem
    print('Determinant positive coefficient count:', positive(shift_cone(det)), flush=True)


def finite():
    # For x=1 the variable F=1+dg/r=e-a is integral.  The difference
    # between the positive root and B/M is C/(MF)<C/B<1.
    assert min(plug(B-C, a, Poly(1), L).values()) > 0
    count = roots = 0
    for ell in range(4, 160):
        for aa in range(7*ell+1, 4*ell*ell):
            count += 1
            rr = aa+ell
            gg = aa+rr+1
            mm = ell*(rr+1)*gg+aa*rr
            bb = (aa*(aa+1)+ell)*(rr+1)*gg+aa*(rr+aa*gg)-aa*aa*rr
            ff = bb//mm+1
            if ff*(mm*ff-bb) != aa*aa*(rr+aa*gg):
                continue
            roots += 1
            dd, rem = divmod(rr*(ff-1), gg)
            assert rem or dd <= gg
    print('Finite pairs:', count, 'integral F roots:', roots)


if __name__ == '__main__':
    signs_large_L()
    pair_bounds()
    finite()
