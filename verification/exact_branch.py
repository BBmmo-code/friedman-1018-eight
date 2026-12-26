"""Exact certificate excluding X = -1, g >= 2. Standard library only."""

from itertools import product
from math import comb, isqrt


# Row i, column j stores the coefficient of P**i * g**j.

U1 = [
    [33, -46, 202, 297, 235, 299, 146, 97, 40, 16, 4],
    [-204, -98, -228, -489, -29, -319, -57, -113, -28, -8, -4],
    [179, 176, -271, 423, -480, 174, -224, -52, -40, -16],
    [30, -224, 582, -485, 524, -209, 72, -36, -24],
    [-116, 253, -444, 409, -222, 136, 0, -16],
    [70, -160, 178, -152, 56, 12, -4],
    [-16, 44, -36, 4, 4],
]

V1 = [
    [12, -60, 281, 166, 25, 119, -125, -45, -57, -24, -12, -4],
    [-237, 185, -435, -569, 287, -660, 78, -222, 9, -12, -4, 4],
    [383, -109, -170, 1223, -1214, 971, -518, 270, 20, 32, 24],
    [-149, -251, 1221, -1818, 1962, -1171, 678, -64, 88, 60],
    [-146, 623, -1565, 1941, -1673, 944, -296, 92, 80],
    [186, -599, 1089, -1229, 821, -372, 44, 60],
    [-86, 290, -434, 398, -200, 8, 24],
    [16, -60, 80, -40, 0, 4],
]

U2 = [
    [-36, 69, -223, -355, -246, -306, -170, -72, -48, -9, -4, 1],
    [247, 122, 209, 560, 27, 269, 118, 77, 46, -3, 6, -1],
    [-204, -233, 366, -475, 477, -128, 171, 93, 17, 21, -4],
    [-50, 291, -690, 557, -562, 198, -49, 18, 35, -6],
    [144, -318, 547, -498, 278, -160, -3, 26, -4],
    [-90, 209, -246, 215, -87, -7, 7, -1],
    [24, -66, 60, -18],
    [-1, 3, -3, 1],
]

V2 = [
    [-11, 78, -338, -224, 5, -121, 110, 97, 25, 39, 5, 5, -1],
    [283, -230, 449, 738, -376, 623, 81, 87, 64, -30, 17, -9, 1],
    [-451, 96, 335, -1510, 1323, -831, 307, -101, -130, 14, -39, 6],
    [154, 370, -1553, 2157, -2110, 1106, -521, -73, -13, -92, 15],
    [194, -803, 1923, -2320, 1915, -1003, 261, -36, -122, 20],
    [-234, 761, -1387, 1562, -1057, 472, -43, -89, 15],
    [114, -389, 604, -578, 311, -37, -31, 6],
    [-25, 94, -133, 84, -19, -2, 1],
    [1, -4, 6, -4, 1],
]


def coefficients(rows):
    return {(i, j): c for i, row in enumerate(rows) for j, c in enumerate(row) if c}


def add(*polys):
    result = {}
    for poly in polys:
        for ij, value in poly.items():
            result[ij] = result.get(ij, 0) + value
    return {ij: v for ij, v in result.items() if v}


def mul(*polys):
    result = {(0, 0): 1}
    for poly in polys:
        temp = {}
        for (i, j), c in result.items():
            for (k, l), d in poly.items():
                key = i+k, j+l
                temp[key] = temp.get(key, 0) + c*d
        result = temp
    return result


def negative(poly):
    return {ij: -v for ij, v in poly.items()}


def shift(poly):
    # P = w + g**2 + 15*g, then g = z + 80.
    first = {}
    for (i, j), c in poly.items():
        for k in range(i+1):
            for h in range(i-k+1):
                key = k, j+i-k+h
                term = c*comb(i, k)*comb(i-k, h)*15**(i-k-h)
                first[key] = first.get(key, 0) + term
    result = {}
    for (i, j), c in first.items():
        for k in range(j+1):
            key = i, k
            result[key] = result.get(key, 0) + c*comb(j, k)*80**(j-k)
    return result


def parity(poly, p, g):
    return sum(c*p**i*g**j for (i, j), c in poly.items()) % 2


def check_certificates():
    P = {(1, 0): 1}
    g = {(0, 1): 1}
    one = {(0, 0): 1}
    a = add(P, g)
    L = add(mul(g, P), negative(P), one)
    M = add(mul(P, P), negative(mul(g, g, P)), negative(P), negative(g))
    B = add(M, mul(a, a, L), mul(a, g, g))
    C = mul(g, g, a, add(a, negative(one)))
    pairs = [(coefficients(U1), coefficients(V1)), (coefficients(U2), coefficients(V2))]
    for U, V in pairs:
        E = add(mul(M, V, V), negative(mul(B, U, V)), negative(mul(C, U, U)))
        MV = mul(M, V)
        count = []
        for poly in (U, V, add(MV, E), add(MV, negative(E))):
            shifted = shift(poly)
            assert min(shifted.values()) >= 0 and shifted[0, 0] > 0
            count.append(sum(v > 0 for v in shifted.values()))
        print("positive coefficients of U, V, MV+E, MV-E:", count)
    for p, g, t in product(range(2), repeat=3):
        assert any((parity(U, p, g)*t-parity(V, p, g)) % 2 for U, V in pairs)
    print("parity obstruction verified for all 8 triples")


def params(g, R):
    P = g*g+1+R
    a = P+g
    M = P*R-g
    B = M+a*a*((g-1)*P+1)+a*g*g
    C = g*g*a*(a-1)
    return M, B, C


def check_r(g, R):
    M, B, C = params(g, R)
    disc = B*B+4*M*C
    root = isqrt(disc)
    assert root*root != disc or (B+root) % (2*M) != 0, (g, R, (B+root)//(2*M))


def finite():
    small = large = edge = 0
    for g in range(2, 80):
        K = g*g*(g**3+g*g+g+2)
        H = g**3+g*g-g+1
        bound = K+g+2
        cut = isqrt(bound)
        for R in range(1, cut+1):
            check_r(g, R)
            small += 1
        for T in range(1, (bound-1)//cut+1):
            for R in range(max(cut+1, K//T+1), (bound-1)//T+2):
                P = g*g+1+R
                t = (g-1)*P+H+T
                M, B, C = params(g, R)
                assert (M*t-B)*t != C, (g, R, t)
                large += 1
    for g in range(80, 300):
        for R in range(1, 15*g):
            check_r(g, R)
            edge += 1
    print("finite checks by R, (T,R), and edge R:", small, large, edge)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that certificate checks are enabled.")
    check_certificates()
    finite()
    print("All checks passed.")
