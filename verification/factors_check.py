"""Check the displayed identities using sparse integer polynomials."""
from factors_poly import Poly, a, x, L

H = a
d = L
k = x+1
Z = x*x+x+1
H0 = k*Z+x-1
aa = H-x
M = k*(Z*H+x*x)
B = k*(aa*H-x*x)*(H+1)-aa*H+aa*aa*k
C = aa*k*H*H
D = aa*H-k*x*d
b = (H+1)*(x+k*d)
assert D*b-(d-aa)*aa*(H+k*d) == -(M*d*d-B*d-C)
assert Z*d-H*(H+1-x) == Z*(d-k*H)-H*(H-H0)
s0 = k*Z*(H-1)-x
def P(s):
    return s*(s+B)-M*C
assert P(s0+1) == (H-H0)*(k*H**2+(x**3+2*x+1)*H-H0)
assert P(s0).deg() == 2
assert P(s0).coeff(2) == -x**4-2*x**3-4*x*x-2*x
assert P(s0).coeff(1) == -x**6-2*x**5-5*x**4-7*x**3-10*x*x-8*x-2
print('All six polynomial checks passed.')
