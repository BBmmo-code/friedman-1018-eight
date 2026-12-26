"""Exact checks for rows.md, using only the Python standard library."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def verify_identities():
    # Each difference is a polynomial of degree at most 8 in each variable.
    # Substitute M = A^2 - n A W - W^2 to check the two general evaluations.
    for n, A, W in product(range(9), repeat=3):
        M = A*A - n*A*W - W*W
        X, L = A - n*W, n*n - n + 2

        def mp(x):
            return M*x*x - (A*(A+W) + M*n)*x + A*n*(A*n+W)

        assert mp(L-1) == M*(L-1)*(n-1)**2 + A*(n-1)*(A-(n-1)*W)
        assert mp(L) == M*(L*(L-n) + n-2) - (n+2)*W*W - 2*W*X

    for n in range(2, 11):
        A = n*n - n + 1

        def first(x):
            return x*x - n*(A+1)*x + A*(n*A+n-1)

        assert first(A+n+1) == 2*A + n + 1
        assert first(A+n+2) == (4-n)*A + 2*(n+2)
        if n <= 4:
            disc = (n*(A+1))**2 - 4*A*(n*A+n-1)
            assert disc == {2: -20, 3: -68, 4: 276}[n]
        A, L = n*n+1, n*n-n+2

        def second(x):
            return x*x - (A*(A+n)+n)*x + A*n*(A*n+n)

        assert second(L) == n*n*(n-2)**2 - 7*n + 2
        assert second(L+1) == -5*n**3 + 4*n*n - 11*n + 6


def verify_unit_ratio():
    def p(x):
        return x*x-(g*g*t+(g-1)*t*t+L)*x+g*(g*t-1)*(e*t-1)

    for g, L, t in product(range(9), repeat=3):
        e = g+t
        J = g-L*(t-(L-1)*g)
        z = (g+1)*t+L-2
        rem = t*(t*t-(L-2)*g*t-L*g*g-1)
        assert p(z)-rem == (g+L-1)*t*t+((L-4)*(g+1)+1)*t+g+4-2*L
        assert p(z+1)-rem == (-g*(g-L*L+1)-J+L-1)*t+g+1-L
    for g in range(2, 11):
        e, L = g*g+1, g
        t = e-g
        assert p(e*g+1) == 2*g*g-g+2
        assert p(e*g+2) == -g**4*(g-2)-2*g*g*(g-3)-3*(g-2)


def verify_integral_m():
    for e, g, m, u, v in product(range(5), repeat=5):
        x, S = e*m+u, e*e*m+e
        assert (x-e)*(x-g)-v*(S-x) == (
            e*e*m*(m-1-v)+e*(m-1)*(v-g)+u*((2*m-1)*e+u+v-g)
        )
    for m, j, r in product(range(6), repeat=3):
        u = j*(m-1)+r
        g = m-1+2*u+j
        assert ((g+1)*u+j)*r-m*u*(u+j) == u*((2*r-j)*r-j*m*(m-2*r))+j*r
    for m in range(4):
        def gap(j):
            return (4*m-5*j-5)*(5*j*(m-1)+2*m-5)-25*m*(m+j+1)
        assert gap(2) == 23*(m-13)**2 + 283*(m-13) + 17
        assert 9*gap(Fraction(m, 3)) == 35*m**3-368*m*m-345*m+225
    table = []
    for m in range(2, 13):
        for r in range(2*m//5+1, (m+1)//2):
            for j in range(2, (2*r-1)//3+1):
                u = j*(m-1)+r
                B = 2*r-j-Fraction(j*m*(m-2*r), r)
                N = (u*B+j)/m
                assert N <= 0 or N.denominator > 1
                table.append((m, r, j, str(N)))
    assert len(table) == 5
    print("Small m:", table)


def verify_remainders():
    for e, g, N, a in product(range(10, 18), range(4, 9), range(2, 4), range(18, 24)):
        S = Fraction(e*g*(e-g), N)
        ac = (S-e)*(S-g)/e
        k = ac*(e-g)/(S*g)
        L = (e-g)**2-N*k
        T = N*e-L*g
        J = N*N*g-L*T
        assert g*J == T*T-N**3
        m = (S-e)/(e*e)
        i = (g-1)*a+g-m*(e*g+N)+1
        delta = i-m
        Z, beta = 2*N-N*N*delta, g-N*i
        p = L-N*N-N*(N*a-(g+1)*(e-g))
        R = N*T-p*g
        assert R == L-p-2*N*N+N*N*delta
        assert (p*p+N*L*p-N**4)*g*g+(2*p+N*L)*R*g+R*R == N**5
        r = -p
        assert g*N*(N-Z-beta*r) == (
            N*T*T + (2*N*(N-1)+Z-r)*T + J + 2*N*r*g - (N+r)*g*Z
        )


def verify_scaled_identities():
    for i, b, N, T in product(range(2, 7), range(1, 9), (101, 317), (127, 672)):
        s = Fraction(1, N)
        g, Y = N*i+b, T*s
        e = (g*g+N)/Y
        S = e*g*(e-g)/N
        ac = (S-e)*(S-g)/e
        k = ac*(e-g)/(g*S)
        L, J = (e-g)**2-N*k, Fraction(T*T-N**3, g)
        z = b+2-Y
        D, h = i*i+i-1, (b+2)*i-1
        K = i*h*N-D*T
        G, H = i+b*s, i+(b-1)*s
        R, M = G*G+s, i+(b-Y)*s
        X = G+(1-M)*s
        U = (M+(i-1-Y)*Y*s*s/R)/H
        a = e*(M+s*U)
        assert (g-1)*a+g-M*(e*g+N) == i-1
        err = U*(U-X*Y/R) + s*Y*((2*M-1)*(i-1-Y)/H+(Y-b)*(M-1+s*U))/R
        estimate = (i*(2*i*(Y-1)-b+1)/H
                    + Y*((b-Y)/M-i*(1-1/M)*(b*G+1+i*(M-1))/R)-i*i*err/M)
        P = a*a-(S-k)*a+ac
        assert K-estimate == N*N*i*i*g*P/(e*e*M)
        p = L-N*N-N*(N*a-(g+1)*(e-g))
        assert p/N == (Y+2+s*(b-Y)-(R-s*s*Y*Y)/(G*Y))/H
        assert (i*Y*Y+b)/G-i*b*b*z == i*(J+b*b*T)/N+N-i*b*b*(b+2)


def verify_rows(bound):
    candidates = roots = 0
    for S in range(3, bound+1):
        for e in range(2, S):
            fh = (S-e)*(S-1)
            ac, rem = divmod(fh, e)
            if rem:
                continue
            k, rem = divmod(fh-ac, S)
            if rem:
                continue
            candidates += 1
            A = gcd(S, e)
            C, F = S//A, e//A
            U, V, W = (C-F)//A, (S-1)//F, (e-1)//C
            assert (A*U, F*V, C*W) == (C-F, S-1, e-1)
            assert k == U*V*W and ac == A*U*V
            M = A*A-W*V
            n = M*U
            assert M*F == A+W and V == A*n+W
            assert A*A - n*A*W - W*W == M > 0
            assert S-k == e+n
            disc = (S-k)**2-4*ac
            if disc >= 0 and isqrt(disc)**2 == disc:
                a, c = (S-k-isqrt(disc))//2, (S-k+isqrt(disc))//2
                assert a*c*e == (S-a)*(S-c) == fh
                assert n == 1 and 1 in (a, c)
                roots += 1
    print(f"S <= {bound}: {candidates} candidates, {roots} integral pairs, all repeat 1")


if __name__ == "__main__":
    verify_identities()
    verify_unit_ratio()
    verify_integral_m()
    verify_remainders()
    verify_scaled_identities()
    print("Polynomial identities passed")
    verify_rows(2500)
