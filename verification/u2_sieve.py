"""All a at most A and fixed J. The modular filter removes only nonsquares."""
from math import isqrt


def disc(a,W,J):
    m = a*J-W
    k = m+J
    N = a*(a+k)
    return m*(m*(N*k-m)**2+4*N**3*k)

def check(J,A):
    primes = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
    patterns = []
    for p in reversed(primes):
        squares = {z*z%p for z in range(p)}
        reps = ((1 << (p*((A+p-1)//p)))-1)//((1 << p)-1)
        patterns.append([reps*sum(1 << w for w in range(p) if disc(a,w,J)%p in squares)
                         for a in range(p)])
    allcount = keep = 0
    for a in range(301,A+1):
        # Bits W=1,...,a-1
        b = (1 << a)-2
        allcount += a-1
        for tab in patterns:
            b &= tab[a%len(tab)]
            if not b:
                break
        keep += b.bit_count()
        while b:
            W = b.bit_length()-1
            b ^= 1 << W
            m = a*J-W
            k = m+J
            d = a+k
            if k*(a*m-W*d)-m*m > 0:
                delta = disc(a,W,J)
                assert isqrt(delta)**2 != delta,(a,W,J)
    print(J,A,allcount,keep,'no square with R>0',flush=True)

if __name__=='__main__':

    for j in range(3,11):
        check(j,100000)


