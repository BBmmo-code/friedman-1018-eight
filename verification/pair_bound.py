"""Exact enumeration for g > a, for all a at fixed x,L. Python 3.10+."""
from math import gcd, isqrt
from functools import lru_cache
from exact_verify import valid


def recover(a, x, L):
    H, r = a+x, a*x+L
    g, p = H+r, r+x
    M = L*g*p+a*x*r
    B = a*a*((g-1)*p+x)+x*a*g*g-M
    C = a*H*g*g
    delta = B*B+4*M*C
    w = isqrt(delta)
    if w*w != delta:
        return
    u, v = B+w, 2*M
    d, dr = divmod(r*u, g*v)
    h, hr = divmod(p*u, v)
    t, tr = divmod(x*u, v)
    if dr or hr or tr:
        return
    S, e = g+h, H+t
    grid = a, S-a, S-d, d, e, S-e, g, h
    if valid(grid):
        raise RuntimeError(("solution", grid))


def coeff(a, x, L):
    H, r = a+x, a*x+L
    g, p = H+r, r+x
    return a*H, (a*H-L)*p*g-a*H*r+a*a*x*g, -g*g*(L*p*g+a*x*r)


@lru_cache(None)
def residues(x, L, q):
    ok = [False]*q
    for a in range(q):
        u, v, w = (k % q for k in coeff(a,x,L))
        for j in range(q):
            if (u+j*(v+j*w)) % q == 0:
                ok[j] = True
    return tuple(ok)


def roots(p, lower):
    """Integer roots on [lower, infinity) for an integer polynomial (degrees 0..4)."""
    while p[-1] == 0:
        p = p[:-1]
    if len(p) == 1:
        return
    # For s >= 0, the sign of p(lower+s) is forced if its coefficients agree.
    c, b, a, d, e = p + [0]*(5-len(p))
    n = lower
    shift = [c+n*(b+n*(a+n*(d+n*e))), b+n*(2*a+n*(3*d+n*4*e)),
             a+n*(3*d+n*6*e), d+4*n*e, e]
    if not shift[0]:
        yield lower
    if min(shift) >= 0 or max(shift) <= 0:
        return
    hi = 2+max(abs(i)//abs(p[-1]) for i in p[:-1])
    if hi <= lower+1:
        return
    # Each interval is [l,r). The sign is constant on the integer points.
    def blocks(poly, l, r):
        while poly[-1] == 0:
            poly = poly[:-1]
        if len(poly) == 1:
            yield l,r,(poly[0]>0)-(poly[0]<0)
            return
        C,B,A,D,E = poly+[0]*(5-len(poly))
        diff = [B+A+D+E, 2*A+3*D+4*E, 3*D+6*E, 4*E]
        def f(t):
            return C+t*(B+t*(A+t*(D+t*E)))
        for u,v,sgn in blocks(diff,l,r):
            if sgn == 0:
                w = f(u)
                yield u,v,(w>0)-(w<0)
                continue
            lo, upper = u,v
            while lo < upper:
                m = (lo+upper)//2
                if sgn*f(m) < 0:
                    lo = m+1
                else:
                    upper = m
            if u < lo:
                yield u,lo,-sgn
            if lo < v and not f(lo):
                yield lo,lo+1,0
                lo += 1
            if lo < v:
                yield lo,v,sgn
    for left,right,sign in blocks(p,lower+1,hi):
        if not sign:
            yield from range(left,right)


def coefficients(x, L):
    # 24 times the polynomial in a, via forward differences at 0.
    cols = []
    for w in zip(*(coeff(i,x,L) for i in range(5))):
        d = []
        while w:
            d.append(w[0])
            w = [q-p for p,q in zip(w,w[1:])]
        c,b,a,v,t = d
        cols.append((24*c, 24*b-12*a+8*v-6*t, 12*a-12*v+11*t, 4*v-6*t, t))
    return list(zip(*cols))


def divisors(n):
    for i in range(1,isqrt(n)+1):
        if not n%i:
            yield i
            if i*i != n:
                yield n//i


def run(N, gmin=0):
    small = big = screened = from_root = 0
    primes = (7,11,13,17,19,23,29,31,37,41,43,47)
    for x in range(1,N+1):
        k = x+1
        for L in range(1,N+1):
            b = x+L
            a0 = max(1,(gmin-b)//k+1)
            if L == x*x:
                # factors.md section 4 excludes d>g; for d<g use H<H0.
                for a in range(a0,k*(x*x+x+1)-1):
                    small += 1
                    recover(a,x,L)
                continue
            cols = coefficients(x,L)
            for h in divisors(abs(L-x*x)):
                B = h**3*b
                den = k*(k*L+x)
                cut = max(a0,isqrt(h*B*(k*k+2*(b+1))//(k*den))+1)
                for a in range(a0+(-x-a0)%h,cut,h):
                    small += 1
                    recover(a,x,L)
                lo = max(1, B*(k*cut-2*(b+1))//(den*k*cut)+1)
                hi = min((B-1)//(4*x*L), (B*(cut+k)-1)//(den*cut))
                if hi < lo:
                    continue
                big += hi+1-lo
                masks = []
                for q in primes:
                    if B%q:
                        ok = residues(x%q,L%q,q)
                        if not all(ok):
                            inv = pow(B,-1,q)
                            masks.append((q,[ok[j*inv%q] for j in range(q)]))
                for j in range(lo,hi+1):
                    for q,ok in masks:
                        if not ok[j%q]:
                            break
                    else:
                        screened += 1
                        poly = [u*B*B+j*(v*B+j*w) for u,v,w in cols]
                        for a in roots(poly,cut):
                            from_root += 1
                            recover(a,x,L)
    print("x,L <=",N,"g >",gmin,"small",small,"j",big,"past sieve",screened,
          "integer roots",from_root,"no solution")


if __name__ == "__main__":
    import sys
    run(*map(int, sys.argv[1:]))


