"""Proof identities and independent regression tests for pair_bound.py."""
from factors_poly import a,x,L,Poly
from pair_bound import coeff, coefficients, roots
from random import Random

H = a+x
r = a*x+L
g = H+r
p = r+x
M = L*g*p+a*x*r
B = a*a*((g-1)*p+x)+x*a*g*g-M
C = a*H*g*g
Q=L**3+2*L**2*a-L**2+L*a**2+x**3*(L+1)+x**2*(L*a**2+L*a+2*L+a**2-a+2)+x*(2*L**2*a+2*L*a**2+2*L*a-2*L+a**2-a-1)+1

for q,t in [(Q,x),(Q-1,-x*x)]:
    F = q*(q+B)-M*C
    assert F.deg()==4 and F.coeff(4)==t
for U in (0,1,2):
    assert (a*H-L*U)*p*g*(1+U)-(r*U-a*g)*a*(H+x*U)==C+B*U-M*U*U
for j in (0,1,2):
    U = j*g*g
    F = (a*H-L*U)*p*(1+U)-(j*g*r-a)*a*(H+x*U)
    u,v,w = coeff(a,x,L)
    assert F==g*(u+j*(v+j*w))
    assert F.deg()<=5
assert min((Q-1).sub(a+1,x+1,L+1).values())>0
print("polynomial signs, degree and identities OK")

rng = Random(1018)
for _ in range(5000):
    x0,L0 = rng.randint(1,400),rng.randint(1,400)
    cols = coefficients(x0,L0)
    n = rng.randint(5,10**7)
    assert [sum(k*n**i for i,k in enumerate(col)) for col in zip(*cols)]==[24*k for k in coeff(n,x0,L0)]
    p0 = [rng.choice([-1,1])]
    for i in range(rng.randint(0,4)):
        c = rng.randint(-10,40)
        p0 = [b-c*t for b,t in zip([0]+p0,p0+[0])]
    lower = rng.randint(1,8)
    assert list(roots(p0,lower))==[s for s in range(lower,41) if not sum(c*s**i for i,c in enumerate(p0))]
    poly = [rng.randint(-40,40) for i in range(5)]
    assert list(roots(poly,lower))==[s for s in range(lower,42) if not sum(c*s**i for i,c in enumerate(poly))]
print("5000 interpolation checks and 10000 root comparisons OK")
