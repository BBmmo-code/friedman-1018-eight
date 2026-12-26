"""Complete the uniform minimum-cell bound using a < g < d and a <= 300."""
from math import isqrt

count=0
for a in range(1,301):
    for x in range(201,a):
        for L in range(1,(a-1)//(x+1)+1):
            r=a*x+L
            g=r+a+x
            A=(L*g*(r+x)+a*x*r)*g
            B=(a*(a+x)+L)*(r+x)*g+a*x*(r+a*g)-a*a*r-2*(A//g)
            C=a*(a+x)*g
            D=B*B+4*A*C
            count+=1
            if isqrt(D)**2==D:
                raise ArithmeticError((a,x,L,D))
print(count,"triples, no square discriminant")

