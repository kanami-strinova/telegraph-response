"""Peak profile of the growing-order balanced family (Python 3.10+, stdlib).

Evaluate at tan(g)^2 = 10 k / (3 V), without subtracting nearly equal
coherences. The output is a ratio at one coupling, not a numerical maximum.
At k <= 4 compare to an independent exact moment and integer-matrix check
at a fixed rational tangent.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import reduce

from repetition_checks import controls, difference, even, signs

SEED = signs("-+-+"), signs("+--+")


def mul(x, y):
    # Store the off-diagonal entries divided by i.
    a, b, c, d = x
    u, v, w, z = y
    return a*u-b*w, a*v+b*z, c*u+d*w, d*z-c*v


def flip(x):
    a, b, c, d = x
    return a, -b, -c, d


def matrix(s, r, t):
    a = 1 / (1+t*t).sqrt()
    b = a*t
    return reduce(mul, ((a, j*b, r*j*b, r*a) for j in s))


def stats(s, r):
    return reduce(lambda x, y: join(x, y, r), ((r, D(j), D(j), D(1)) for j in s))


def join(x, y, r):
    # r^length, sign polynomial, reversed sign polynomial, variance
    p, a, b, v = x
    q, c, d, w = y
    return p*q, a+p*c, d+q*b, v+w+2*r*b*c


def step(x, y, op, neg):
    def blocks(u):
        uu = op(u, u)
        return op(uu, neg(u)), op(neg(u), uu)
    l, h = blocks(x)
    m, j = blocks(y)
    return op(l, m), op(h, j)


def layers(k, r):
    u, v = [stats(s, r) for s in SEED]
    out = []
    for i in range(k-1):
        p, a, b, _ = u
        _, c, d, _ = v
        out.append((p, b*c, a*d))
        if i == k-2:
            u, v = [(q, h, f, w) for q, f, h, w in (u, v)]
        u, v = step(u, v, lambda x, y: join(x, y, r), lambda x: (x[0], -x[1], -x[2], x[3]))
    return out, u[3]


def quotient(data, r, t):
    """Return Delta W / (D_k * (-t^2)^k) by normalized exact identities."""
    x, y = [matrix(s, r, t) for s in SEED]
    q = (x[0]+y[0]-x[3]-y[3])/(2*(1-r**4)*(1+t*t)**2)
    for p, h, hr in data[:-1]:
        b, c = x[1]*y[2], x[2]*y[1]
        x, y = step(x, y, mul, flip)
        num = (x[0]+y[0])*b+(x[3]+y[3])*c
        q *= num/(2*r*t*t*(h+p**6*hr))
    return q*x[2]*y[1]/(r*t*t*data[-1][2])


def dec(f):
    return D(f.numerator)/f.denominator


def check(k, r, data, variance):
    u, v = controls(k)
    corr = Fraction(r)
    assert abs(variance-dec(even(u, 1, corr)[1])) < D("1e-40")
    t = Fraction(1, 5)
    # Integer transfer at tangent 1/5 and correlation +/- 1/2.
    def raw(s):
        return reduce(mul, ((10, 2*j, int(2*r)*j, int(10*r)) for j in s))[0]
    delta = Fraction(raw(u)-raw(v), 104**(len(u)//2))
    expected = delta/(difference(u, v, k, corr)*(-t*t)**k)
    assert abs(quotient(data, r, dec(t))-dec(expected)) < D("1e-40")


def run(r):
    for k in (2, 3, 4, 5, 6, 8, 10, 12):
        data, v = layers(k, r)
        if k <= 4:
            check(k, r, data, v)
        t = (10*k/(3*v)).sqrt()
        ratio = abs(quotient(data, r, t))*D(k).exp()
        print(f"{r:4}  {k:2}  {4*6**(k-1):10}  {ratio:.10f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with localcontext() as ctx:
        ctx.prec = 60
        ctx.Emin = -10**10
        print("   r   k           N  observed / asymptotic peak")
        for correlation in (D("0.5"), D("-0.5")):
            run(correlation)
