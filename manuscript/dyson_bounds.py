"""Rational certificates for the simple-cubic scattering integrals. See Dyson.md."""
from fractions import Fraction as F
from math import comb, isqrt, prod

N, M = 80, 16


def initial():
    a, g = F(-1), F(0)
    for n in range(N):
        for k in range(n+1):
            v = F(comb(2*n, 2*k) * comb(2*k, k)**2
                  * comb(2*n-2*k, n-k), 6**(2*n))
            a += v
            g += v / (6 * (k+1)**2)
    return a, g


def beta(j):
    # B(j+1/2, 2N+1)
    return prod((F(2*i, 2*i+2*j+1) for i in range(1, 2*N+1)),
                start=F(2, 2*j+1))


def odd(n):
    return prod(range(1, 2*n+1, 2))


def sphere(i, j, k):
    return F(odd(i)*odd(j)*odd(k), odd(i+j+k+1))


def angular(d, weighted):
    s = F(0)
    for n in range(d+1):
        for i in range(n+1):
            for j in range(n-i+1):
                k = n-i-j
                c = F(3**n, 2**d * 4**n) * prod(comb(2*h, h) for h in (i,j,k))
                if weighted:
                    t = sphere(i+2,j,k) + sphere(i,j+2,k) - 2*sphere(i+1,j+1,k)
                else:
                    t = sphere(i,j,k)
                s += c*t
    return s


def pi_range():
    def atan_range(q):
        t = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(40))
        return t, t+F(1, 81*q**81)
    a,b = atan_range(5)
    c,d = atan_range(239)
    return 16*a-4*d, 16*b-4*c


def tail(weighted):
    j = 2 if weighted else 0
    factor = F(3,2) if weighted else F(1)
    p,q = pi_range()
    z = 10**40
    r = isqrt(6*z*z)
    lo = F(3*r, 2*z)/q**2
    hi = F(3*(r+1), 2*z)/p**2
    poly = [angular(d, weighted) for d in range(M)]
    main = sum(c*beta(j+d) for d,c in enumerate(poly))
    excess = 2*sum(poly)*F(2,3)**(2*N)
    rest = 3*F(3,2)**M*beta(j+M)
    outside = 4*F(2,3)**(2*N)
    return lo*factor*(main-excess), hi*factor*(main+rest)+outside


def check(name, bounds, digits=14):
    z = 10**digits
    l,h = bounds
    a,b = (z*l).__floor__(), (z*h).__ceil__()
    assert 0 < l < h and b-a <= 2
    print(f"{name}: ({a}, {b}) / {z}")


if __name__ == "__main__":
    a0, g0 = initial()
    a = tuple(a0+x for x in tail(False))
    g = tuple(g0+x for x in tail(True))
    q = tuple(1+2*x/3+4*y/(3*(1-y)) for x,y in zip(a,g))
    check('alpha',a)
    check('Gamma',g)
    check('Q(1/2)',q)
