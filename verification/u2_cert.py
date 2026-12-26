"""Exact open-unit-interval certificates for a<d<g and J=1,2."""
from fractions import Fraction
from functools import lru_cache
from math import comb, lcm
from pathlib import Path
import json
from flint import fmpz_mpoly_ctx, fmpz_mat

R = fmpz_mpoly_ctx.get(('u', 'x'))
u, x = R.gens()
one = R.constant(1)
boxes = {'A': ('0', '1/300', '0', '10'),
         'B': ('0', '1/10', '0', '1'),
         'C': ('0', '1/10', '0', '1'),
         'D': ('0', '1/300', '1/10', '3/5'),
         'D0': ('0', '1/300', '1/10', '3/10'),
         'D1': ('0', '1/300', '3/10', '3/5')}


def reduce_row(J, row):
    K = x-1
    M = K-u*J
    W = J-M
    Q = x*x-J*x-1
    rho = K*Q-u*(J*K*(1+x)+M*M)
    B = x*(K+u*J)+M*x*x-u*u*M*M
    C = K*(J*x-u*M*M)
    h = u*x
    # Each pair (p,q) represents p Z + q, where Z^2=B Z-h C.
    G = (-M*u, h*M*(x*(x-u*M)-1))      # h rho G
    E = (x*G[0], x*G[1]+u*M*h*rho)     # h rho E
    I = (M*G[0]-rho, M*(G[1]-h*rho))   # h rho K I
    r = (K*G[0]-(1+u)*I[0], K*(G[1]-h*rho)-(1+u)*I[1])
    z = {'j': (one, 0*one),
         'T': (J*u-W, h*(u*W*W-(J*u-W))),
         'e': (K*E[0], K*E[1]), 'I': I, 'r': r}

    @lru_cache(None)
    def mon(word):
        if not word:
            return 0*one, one
        y, w = mon(word[:-1])
        p, q = z[word[-1]]
        return y*q+w*p+B*y*p, w*q-h*C*y*p

    def degrees(s):
        assert all(k in 'adjTerI' for k in s)
        n = sum(s.count(k) for k in 'erI')
        t = s.count('j')+s.count('T')
        return len(s)+t-s.count('I'), n, n+t

    D, N, H = map(max, zip(*(degrees(s) for s in row)))
    L = u**D*(K*rho)**N*h**H
    U = V = 0*one
    for s, c in row.items():
        assert type(c) is int
        d, n, i = degrees(s)
        y, w = mon(s.replace('a', '').replace('d', ''))
        t = c*x**s.count('d')*u**(D-d)*(K*rho)**(N-n)*h**(H-i)
        U += t*y
        V += t*w
    return U, V, L, h, B, C


def tests(J, row, steps):
    U, V, L, h, B, C = reduce_row(J, row)
    for k in (0, 1):
        p, q = h*k, one
        for _ in range(steps):
            p, q = h*C*q, B*q-p
        yield U*p+V*q
        yield (L-V)*q-U*p


@lru_cache(None)
def translate(J, n):
    # (x+alpha)^i in the basis 1, alpha, with alpha^2=J alpha+1.
    A, B = [1], [0]
    for _ in range(n):
        A.append(B[-1])
        B.append(A[-2]+J*B[-1])
    return [fmpz_mat([[comb(i, j)*v[i-j] if j <= i else 0 for j in range(n+1)]
                      for i in range(n+1)]) for v in (A, B)]


def shifted(J, sec, poly):
    m, n = map(int, poly.degrees())
    mat = fmpz_mat(m+1, n+1)
    for (i, j), v in poly.to_dict().items():
        mat[i, j] = v
    terms = {}
    for k, T in enumerate(translate(J, n)):
        for i, row in enumerate((mat*T).tolist()):
            for j, v in enumerate(row):
                if not v:
                    continue
                p, q = {'A': (i+j, j), 'B': (2*i+j, i+j),
                        'C': (2*i+j, i), 'D': (i, j)}[sec]
                terms[p, q, k] = v
    mi = min(i for i, j, k in terms)
    mj = min(j for i, j, k in terms)
    m = max(i for i, j, k in terms)-mi
    n = max(j for i, j, k in terms)-mj
    return [fmpz_mat([[terms.get((i+mi, j+mj, k), 0) for j in range(n+1)]
                      for i in range(m+1)]) for k in (0, 1)]


@lru_cache(None)
def box_matrix(d, lo, hi):
    # Column i is c^(d-i) (b+e t)^i (1+t)^(d-i).
    c = lcm(lo.denominator, hi.denominator)
    b, e = int(c*lo), int(c*hi)
    col = [comb(d, j)*c**d for j in range(d+1)]
    rows = [col]
    for _ in range(d):
        y = []
        for j in range(d+1):
            t = b*col[j]+(e*col[j-1] if j else 0)
            assert t % c == 0
            y.append(t//c-(y[-1] if j else 0))
        rows.append(y)
        col = y
    return fmpz_mat(rows).transpose()


def positive(J, A, B):
    # 2(A+B alpha)=(2A+J B)+B sqrt(J^2+4).
    L = 2*A+J*B
    if B == 0:
        return L > 0
    if B > 0:
        return L >= 0 or L*L < (J*J+4)*B*B
    return L > 0 and L*L > (J*J+4)*B*B


def verify(J, sec, bd, row, steps):
    lo, hi, left, right = map(Fraction, bd)
    stats = []
    for f in tests(J, row, steps):
        A, B = shifted(J, sec, f)
        m, n = A.nrows()-1, A.ncols()-1
        M = box_matrix(m, lo, hi)
        N = box_matrix(n, left, right).transpose()
        y, z = (M*A*N).entries(), (M*B*N).entries()
        assert all(positive(J, a, b) for a, b in zip(y, z)), (J, sec, len(stats))
        stats.append((m, n))
    return stats


if __name__ == '__main__':
    rows = json.loads(Path(__file__).with_name('u2_cert.json').read_text(encoding='utf-8'))
    assert set(rows) == {'1A','1B','1C','1D','2A','2B','2C','2D0','2D1'}
    for name, row in rows.items():
        steps = 17 if name.startswith('2D') else 21
        dims = verify(int(name[0]), name[1], boxes[name[1:]], row, steps)
        print(name, len(row), steps, dims, 'positive', flush=True)

