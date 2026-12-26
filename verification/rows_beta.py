"""Outward-rounded interval certificates for the positive beta branch."""

from collections import Counter
from math import gcd
from sys import argv

from rows_nbound import check_t


SCALE = 1 << 48


class Interval:
    """The endpoints are integers in units of 1/SCALE."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        if isinstance(other, int):
            return Interval(self.lo+other*SCALE, self.hi+other*SCALE)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            u, v = self.lo*other, self.hi*other
            return Interval(min(u, v), max(u, v))
        products = (self.lo*other.lo, self.lo*other.hi,
                    self.hi*other.lo, self.hi*other.hi)
        return Interval(min(products)//SCALE, -(-max(products)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            assert other > 0
            return Interval(self.lo//other, -(-self.hi//other))
        return self * (1/other)

    def __rtruediv__(self, other):
        assert self.lo > 0 and isinstance(other, int) and other >= 0
        num = other*SCALE*SCALE
        return Interval(num//self.hi, -(-num//self.lo))

    def integers(self):
        return range(-(-self.lo//SCALE), self.hi//SCALE+1)


def compatible(b, i, s, Y, G, H, R):
    p_over_N = (Y+2+s*(b-Y)-(R-s*s*Y*Y)/(G*Y))/H
    z = b+2-Y
    return (p_over_N.hi > 0 and (b*p_over_N-z).integers()
            and ((i*Y*Y+b)/G-i*b*b*z).integers())


def possible_K(b, i, bound, first, last):
    """All possible integral K for the closed N interval [first, last]."""
    s = Interval(SCALE//last, -(-SCALE//first))
    G, H = i+b*s, i+(b-1)*s
    R = G*G+s
    D, h = i*i+i-1, (b+2)*i-1
    initial = (i*h+Interval(-bound*SCALE, bound*SCALE)*s)/D
    Y = Interval(max(SCALE, initial.lo), min((b+2)*SCALE, initial.hi))
    if Y.lo > Y.hi or not compatible(b, i, s, Y, G, H, R):
        return ()
    for _ in range(5):
        M = i+(b-Y)*s
        X = G+(1-M)*s
        U = (M+(i-1-Y)*Y*s*s/R)/H
        err = U*(U-X*Y/R) + s*Y*((2*M-1)*(i-1-Y)/H+(Y-b)*(M-1+s*U))/R
        K = (i*(2*i*(Y-1)-b+1)/H
             + Y*((b-Y)/M-i*(1-1/M)*(b*G+1+i*(M-1))/R) - i*i*err/M)
        if not K.integers():
            return ()
        refined = (i*h-K*s)/D
        Y = Interval(max(Y.lo, refined.lo), min(Y.hi, refined.hi))
        if Y.lo > Y.hi:
            return ()
    if not compatible(b, i, s, Y, G, H, R):
        return ()
    return K.integers()


def verify_pair(b, i, stats):
    D, h = i*i+i-1, (b+2)*i-1
    bound = i*(3*b+14)+2*b*b+15*b+20
    max_N = (i**3*(h*b+bound)**2 + D*D*b**3)//i
    divisor = gcd(i*h, D)
    modulus = D//divisor
    inverse = pow(i*h//divisor, -1, modulus)
    pending = [(101, max_N)]
    while pending:
        first, last = pending.pop()
        stats["intervals"] += 1
        candidates = possible_K(b, i, bound, first, last)
        if not candidates:
            continue
        if (last-first)//modulus * len(candidates) > 500:
            mid = 2*first*last//(first+last)
            assert first <= mid < last
            pending.extend(((first, mid), (mid+1, last)))
            continue
        for K in candidates:
            if K % divisor:
                continue
            residue = (K//divisor)*inverse % modulus
            lower = first + (residue-first) % modulus
            for N in range(lower, last+1, modulus):
                stats["pairs"] += 1
                if K*(K-D*b**3) % N:
                    continue
                g = N*i+b
                T = (i*h*N-K)//D
                if T < N or (T*T-N**3) % g:
                    continue
                stats["triples"] += 1
                check_t(N, g, T, stats)


if __name__ == "__main__":
    limit = int(argv[1])
    stats = Counter(intervals=0, pairs=0, triples=0, ratios=0, roots=0)
    for b in range(1, limit+1):
        for i in range(2, (b+2)*(b+5)+1):
            verify_pair(b, i, stats)
        if b % 10 == 0 or b == limit:
            print(f"1 <= beta <= {b}", dict(stats), flush=True)
