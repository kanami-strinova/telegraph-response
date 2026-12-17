"""Checks for the three-state exception and the fixed-total-time rates.

Python 3.10+. The reset-chain calculation is exact over the rationals.
The fixed-time ratios are high-precision numerical illustrations.
"""
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import factorial


def propagate(old, sign):
    # Taylor coefficients in the real moment-generating variable, with
    # t in [0,1] local to this slot. Each term in a component has key
    # (p,d,b) and value times exp(-p*lambda*t)*t**d/lambda**b.
    # Pi projects to constants, I-Pi decays at rate lambda=log(2).
    # Integrate u'_j = -lambda*(I-Pi) u_j + sign*diag(-1,0,1) u_{j-1}.
    final = []
    previous = {}
    for j in range(5):
        block = [defaultdict(Q) for _ in range(3)]
        for a in (0, 1):
            for i in range(3):
                for h in range(3):
                    weight = Q(1, 3) if a == 0 else int(i == h)-Q(1, 3)
                    for b, c in old[j][h].items():
                        block[i][a, 0, b] += c*weight
                    if j == 0 or h == 1:
                        continue
                    for (p, d, b), c in previous[h].items():
                        val = c*weight*sign*(h-1)
                        if a == p:
                            block[i][p, d+1, b] += val/(d+1)
                        else:
                            for l in range(d+1):
                                term = (val*(-1)**l*factorial(d) /
                                        (factorial(d-l)*(a-p)**(l+1)))
                                block[i][p, d-l, b+l+1] += term
                            block[i][a, 0, b+d+1] -= term
        out = [defaultdict(Q) for _ in range(3)]
        for i in range(3):
            for (p, _, b), c in block[i].items():
                out[i][b] += c/(2**p)
        previous = block
        final.append(out)
    return final


def reset(word):
    state = [[{0: Q(j == 0)} for _ in range(3)] for j in range(5)]
    for c in reversed(word):
        state = propagate(state, 1 if c == '+' else -1)
    return [[sum(v[b] for v in row)*factorial(j)/3 for b in range(5)]
            for j, row in enumerate(state)]


def test_reset():
    p, q = reset("++-++---+"), reset("++---+--+")
    assert p[:4] == q[:4]
    diff = [u-v for u, v in zip(p[4], q[4])]
    assert diff == [0, 0, Q(26, 24), -Q(21, 24), 0]
    print("Three-state difference in increasing powers of 1/log(2):", diff)


def fixed_time(k, beta=Decimal(2)):
    # Computational check at total duration 1, gamma=beta/2.
    n = 4*6**(k-1)
    r = (-beta/n).exp()
    a = -(1-r)*(1+r*r-r**12*(1-r*r))
    b = (1-r)*(1-r*r+r**12*(1+r*r))
    h = (1-r)**3*(1+r)*(1+r*r)
    hr = -h
    skew = -2*r*(1-r)**2*(1-r**4)
    for i in range(k-2):
        length = 4*6**i
        x = r**length
        skew *= -4*x*r*(h+x**6*hr)
        p, q = 1+x-x*x, -1+x+x*x
        h, hr = q*q*a*b, p*p*a*b
        a, b = a*(p+x**18*q), b*(p+x**18*q)
    d = abs(-4*r**(1+n//6)*hr*skew)
    ell = ((beta/(2*n)).exp()-(-beta/(2*n)).exp())/beta
    norm_d = d*Decimal(18)**(k*k)/(beta**2/96)**k
    norm_c = d*ell**(2*k)*Decimal(648)**(k*k)/(3*beta**2/128)**k
    return norm_d, norm_c


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test_reset()
    with localcontext() as ctx:
        ctx.prec = 160
        for k in (4, 8, 16, 32, 64):
            d, c = fixed_time(k)
            print(f"k={k:2d}, ratio to discrete scale {d:.9g}, continuous {c:.9g}")
