"""Exact certificates for the g>d branch. No third-party packages."""
from collections import defaultdict
from functools import lru_cache
from math import comb


class Poly(dict):
    def __init__(self, obj=0):
        if isinstance(obj, int):
            obj = {(0, 0, 0, 0): obj}
        super().__init__((k,c) for k,c in obj.items() if c)

    def __add__(self, other):
        out = defaultdict(int, self)
        for k,c in Poly(other).items():
            out[k] += c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-c for k,c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({k:c*other for k,c in self.items()})
        out = defaultdict(int)
        for (i,j,k,l),c in self.items():
            for (u,v,w,z),d in other.items():
                out[i+u,j+v,k+w,l+z] += c*d
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        return Poly(1) if n == 0 else self * (self**(n-1))

    def divide(self, other):
        key = max(other)
        assert other[key] == 1
        out = Poly(0)
        r = self
        while r:
            pos = max(r)
            q = tuple(x-y for x,y in zip(pos,key))
            assert min(q) >= 0
            add = Poly({q:r[pos]})
            out += add
            r -= other * add
        assert out * other == self
        return out

    def sub(self, *args):
        @lru_cache(None)
        def term(i,n):
            return Poly(args[i])**n
        out = defaultdict(int)
        for powers,c in self.items():
            z = Poly(c)
            for i,n in enumerate(powers):
                if n:
                    z = z * term(i,n)
            for key,val in z.items():
                out[key] += val
        return Poly(out)

    def coeff(self, index):
        return Poly({(i,j,0,l):c for (i,j,k,l),c in self.items() if k == index})

    def scale_j(self, D, num):
        assert max(k for i,j,k,l in self) <= 3
        return sum((self.coeff(s) * num**s * D**(3-s) for s in range(4)), Poly(0))


a,B,J,t = [Poly({tuple(int(i==j) for i in range(4)):1}) for j in range(4)]
W = a-B
m = a*J-W
k = m+J
d = a+k
R = k*(a*m-W*d)-m*m
D = d*d*(k*a-m)+a*a*(k*d-m)-R
V = d*(a+t-1)-a*a*(a+J)
A = a*a*(a*d+m)
assert d*d*(a*d-m) == A+D+R
q = (V*(V+D+2*R)-R*A).divide(d)
j = a*a-a-t+1
assert q == d*j*j-(a*a*d*(k+J)+a*m*d*d-m*m)*j+a*a*k*(a*a*J*d-m*m)
G = t**3*J-t*t*a*a-t*a*(t*B-3*t+1)+t**3-2*t*t-t*B+4*t-1
T = t*((t-1)*(t*t+1)*B+a*G)-2*G-(6*t*t-5*t+1)
L = t**3*(t*a-2)
N = L*J-T
assert all(k == 0 for i,j,k,l in N)
assert all(l >= 1 for i,j,k,l in T-1)
Z = (-G-t*t+(t-1)*T).divide(t**3)
Lz = a*t*t-a*t-2*t+1
Nz = Lz*J-Z
assert all(k == 0 for i,j,k,l in Nz)


def signs(z):
    assert min(z.values()) > 0 and z.get((0,0,0,0),0) > 0
    return len(z)


def positive(z, a0, t0, r=1, s=1):
    # B=a*r*v/(s*(1+v)). Clear the denominator with its actual degree.
    n = max(j for i,j,k,l in z)
    f = defaultdict(int)
    for (i,j,k,l),c in z.items():
        for h in range(n-j+1):
            f[i+j,j+h,k,l] += c*comb(n-j,h)*r**j*s**(n-j)
    return signs(Poly(f).sub(a+a0,B,J,t0))


def verify():
    shifted = q.sub(a,B,J+2,t)
    coefs = [-shifted.coeff(i) for i in range(3)] + [shifted.coeff(3)]
    cuts = [N-1-2*L, -q.scale_j(L,N-1), q.scale_j(L,N+1)]
    for n in [2,3]:
        print("t =",n,[positive(z,301,n) for z in coefs + cuts])
    base = J-G.sub(a,B,J,1)
    bounds = [base-2,-q.sub(a,B,base,1),q.sub(a,B,base+1,1)]
    print("t = 1", [positive(z,301,1) for z in coefs + bounds])
    # Check that J=1 is impossible under the same size hypotheses.
    v1 = -V.sub(a,B,1,t)
    print("V at J=1", [positive(v1,301,n) for n in (1,2,3)])
    extra = [Nz-1-2*Lz, -q.scale_j(Lz,Nz-1), q.scale_j(Lz,Nz+1)]
    print("t >= 4", [positive(z,6*(t+4)**2,t+4,2,3) for z in coefs + cuts[:2] + extra])
    assert R.sub(a,2,J,t) == (3*a+2)*J**2-(a**3-8)*J+a**3-3*a*a+4
    r2 = R.sub(a,2,J,t)
    print("B=2",signs((-r2).sub(a+20,B,1,t)),
          signs((-r2.scale_j(4,a*a)).sub(a+20,B,J,t)))


def eliminate(h):
    C = (t-1)*(t*t+1)
    b0 = a*(t*t-t+1-h*t*(t-1))+4*t-3+h*(2*t-1)
    assert C*B-b0 == (2*t-1+a*t*(1-t))*((T-1).divide(t)-h) + (a*t-2)*t*t*Z
    F = q.scale_j(L,N+1+h*t)
    assert max(j for i,j,k,l in F) == 3
    E = sum(c*a**i*t**l*b0**j*C**(3-j) for (i,j,k,l),c in F.items())
    E = E.divide((a*t-2)**3*t**9)
    assert max(i for i,j,k,l in E) == 7
    assert all(j==k==0 for i,j,k,l in E)
    shifted = E.sub(a+6*t*t,B,J,t)
    leading = Poly({pos:c for pos,c in shifted.items() if pos[0]==7})
    rest = shifted-leading
    assert min(leading.sub(a,B,J,t+100).values())>0
    print("h =",h,"shifted terms",len(leading.sub(a,B,J,t+100)),signs((-rest).sub(a,B,J,t+100)))
    p = (16*t**4-48*t**3+56*t*t-79*t+81 if h==0 else
         16*t**3-28*t*t+5*t-28)
    def value(y):
        return sum(c*4**(7-i)*y**i*t**l for (i,j,k,l),c in E.items())
    print("neighboring integers",[signs(z.sub(a,B,J,t+100)) for z in
          (p-24*t*t, -value(p), value(p+1))])
    same = 0
    for n in range(4,100):
        coeff = [sum(c*n**l for (i,j,k,l),c in shifted.items() if i==r) for r in range(8)]
        assert coeff[0] and coeff[7]>0
        signs0 = [c>0 for c in coeff if c]
        assert signs0 == sorted(signs0)
        if coeff[0]>0:
            same += 1
            continue
        def ev(x):
            return sum(c*x**j for j,c in enumerate(coeff))
        lo,hi=0,1
        while ev(hi)<0:
            lo,hi=hi,2*hi
        while hi-lo>1:
            m0=(lo+hi)//2
            if ev(m0)<0:
                lo=m0
            else:
                hi=m0
        assert ev(lo)<0<ev(hi)
    print("finite t checked",96,"without positive root",same)


if __name__ == "__main__":
    verify()
    eliminate(0)
    eliminate(1)

