"""Enumerate the entire normalized g > d branch at bounded a, with unbounded g."""
from functools import lru_cache
from math import isqrt
from exact_verify import valid


def discriminant(a, w, J):
    m = a*J-w
    k = m+J
    N = a*(a+k)
    return m*(m*(N*k-m)**2+4*N**3*k)


@lru_cache(maxsize=None)
def pattern(prime, a, w):
    squares = {i*i % prime for i in range((prime+1)//2)}
    return sum(1 << J for J in range(prime) if discriminant(a, w, J) % prime in squares)


def search(bound):
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
    totals = [0]*6
    for a in range(3, bound+1):
        limit = a*(2*a+1)
        repeats = [(p, ((1 << (p*((limit+p-1)//p)))-1)//((1 << p)-1)) for p in primes]
        for w in range(1, a-1):
            # Bit J corresponds to the integer J, with 1 <= J < limit.
            mask = (1 << limit)-2
            totals[0] += limit-1
            for p, block in repeats:
                mask &= pattern(p, a % p, w % p)*block
                if not mask:
                    break
            totals[1] += mask.bit_count()
            while mask:
                J = mask.bit_length()-1
                mask ^= 1 << J
                m = a*J-w
                k = m+J
                d = a+k
                R = k*(a*m-w*d)-m*m
                if R <= 0:
                    continue
                disc = discriminant(a, w, J)
                root = isqrt(disc)
                if root*root != disc:
                    continue
                totals[2] += 1
                D = d*d*(k*a-m)+a*a*(k*d-m)-R
                assert D*D+4*R*d*d*(a*d-m) == disc
                g, rem = divmod(m*(D+root), 2*R*d)
                if rem or g <= d:
                    continue
                totals[3] += 1
                e, rem = divmod(d*g+m, a)
                if rem:
                    continue
                n, rem = divmod(a*d*(e-g), m)
                if rem:
                    continue
                totals[4] += 1
                v = a, n-a, n-d, d, e, n-e, g, n-g
                if min(v) > 0 and a < n-d and valid(v):
                    totals[5] += 1
                    print("solution", v, flush=True)
    print("bound a", bound, "all, sieve, square, g, e and n, valid:", totals)


if __name__ == "__main__":
    import sys
    search(int(sys.argv[1]))

