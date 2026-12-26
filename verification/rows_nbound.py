"""Finite verification of g < e < a by N = eg(e-g)/S. Standard library only."""

from collections import Counter
from math import gcd, isqrt
from sys import argv


def primes_through(limit):
    flags = bytearray([1]) * (limit+1)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes((limit-p*p)//p + 1)
    return [i for i in range(2, limit+1) if flags[i]]


def divisors(value, primes, extra=1):
    factors = {}
    for v in (extra, value):
        for p in primes:
            if p*p > v:
                break
            while v % p == 0:
                v //= p
                factors[p] = factors.get(p, 0)+1
        if v > 1:
            factors[v] = factors.get(v, 0)+1
    result = [1]
    for p, exponent in factors.items():
        base = result[:]
        power = 1
        for _ in range(exponent):
            power *= p
            result.extend(d*power for d in base)
    return result


def check(N, g, e, stats):
    if e <= g or g <= N or (N*(e*e-N)) % g:
        return
    S, r = divmod(e*g*(e-g), N)
    if r:
        return
    fh = (S-e)*(S-g)
    ac, r = divmod(fh, e)
    if r:
        return
    k, r = divmod(ac*(e-g), S*g)
    if r or k < 1 or S-k <= 2*e:
        return
    stats["ratios"] += 1
    disc = (S-k)**2-4*ac
    if disc <= 0 or isqrt(disc)**2 != disc:
        return
    a = (S-k-isqrt(disc))//2
    if a <= e:
        return
    c, d = S-k-a, a+k
    b, f, h = S-a, S-e, S-g
    values = a, b, c, d, e, f, g, h
    assert min(values) > 0 and e < a < c
    assert a+b == c+d == e+f == g+h and a*c*e == b*d*g == f*h
    stats["roots"] += 1
    if len(set(values)) == 8:
        raise ArithmeticError(("solution", N, values))


def check_t(N, g, T, stats):
    e, rem = divmod(N*(g*g+N), T)
    if not rem:
        check(N, g, e, stats)


def verify_N(N, primes, stats):
    n2, n3, n4, n5 = N**2, N**3, N**4, N**5
    # First rectangle, e | N(g^2+N).
    for g in range(N+1, n2+1):
        for e in divisors(g*g+N, primes, N):
            check(N, g, e, stats)
    # Second rectangle, g | T^2-N^3. The zero case is proved separately.
    for T in range(1, n2+N):
        gap = abs(T*T-n3)
        if gap:
            for g in divisors(gap, primes):
                if g > n2:
                    check_t(N, g, T, stats)
    # The remaining region has p>0 and L<g. Enumerate only feasible residues.
    for L in range(1, max(n3, 4*n2)+1):
        w = N*L
        floor_root = (isqrt(w*w+4*n4)-w)//2
        lo = max(1, floor_root)
        hi = floor_root + (0 if L >= 4*n2+5 else 6)
        for p in range(lo+(L-lo)%N, hi+1, N):
            A = p*p+w*p-n4
            B = 2*p+w
            d = gcd(p, N)
            lower, upper = L-2*p-2*n2, L-p-2*n2+2*N
            values = range(lower+(-lower)%d, upper, d)
            stats["quadratics"] += len(values)
            C, D = L*L+4*n2, 4*n3*A
            for R in values:
                if A == 0:
                    if R == 0:
                        continue
                    roots = (divmod(n5-R*R, B*R),)
                else:
                    # Discriminant is N^2 [(L^2+4N^2) R^2 + 4N^3 A].
                    disc = C*R*R+D
                    if disc < 0:
                        continue
                    root = isqrt(disc)
                    if root*root != disc:
                        continue
                    roots = (divmod(-B*R+N*root, 2*A), divmod(-B*R-N*root, 2*A))
                for g, rem in roots:
                    if rem or g <= n2:
                        continue
                    T, rem = divmod(p*g+R, N)
                    if not rem and T >= n2+N:
                        stats["reconstructions"] += 1
                        check_t(N, g, T, stats)


if __name__ == "__main__":
    limit = int(argv[1])
    primes = primes_through(limit**2+limit)
    stats = Counter(ratios=0, quadratics=0, reconstructions=0, roots=0)
    for N in range(2, limit+1):
        verify_N(N, primes, stats)
        if N % 25 == 0 or N == limit:
            print(f"2 <= N <= {N}", dict(stats), flush=True)
