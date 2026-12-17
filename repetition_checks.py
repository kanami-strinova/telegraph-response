"""Exact checks of signed repetition, and a numerical illustration of the peak.

Python 3.10+, standard library. The moment checks never use a transfer
matrix. The peak illustration subtracts two integer numerators before any
rounding. It evaluates the predicted asymptotically optimal coupling and
does not numerically optimize the response.
"""
from fractions import Fraction
from math import comb, exp, factorial


def signs(s):
    assert set(s) <= set('+-')
    return tuple(1 if c == '+' else -1 for c in s)


def lift(u, v):
    x, y = tuple(-s for s in u), tuple(-s for s in v)
    return u+u+x+v+v+y, x+u+u+y+v+v


def controls(k):
    u, v = signs('-+-+'), signs('+--+')
    if k == 1:
        return u, v
    for _ in range(k-2):
        u, v = lift(u, v)
    return lift(u[::-1], v[::-1])


SHORT = (signs('++++--++++------++' '+-+--++-+--+-+-++-' '----++----++++++--'),
         signs('--++++--++++++----' '-++-+--++-+-+--+-+' '++----++------++++'))


def copies(s, m, eta):
    return tuple(x * eta**i for i in range(m) for x in s)


def even(s, k, r):
    # Moments of Z_i = X_i * sum_{h<=i} s_h X_h. Z_i = s_i + eps_{i-1} Z_{i-1}.
    # Scale every moment by denominator(r)**i, so the recurrence is integral.
    p, q = r.numerator, r.denominator
    size = 2*k+1
    rows = [[comb(j, l)*(p if l % 2 else q) for l in range(j+1)]
            for j in range(size)]
    state = [1] + [0]*(size-1)
    for x in s:
        state = [sum(c*m*(x if (j-l) % 2 else 1)
                     for l, (c, m) in enumerate(zip(row, state)))
                 for j, row in enumerate(rows)]
    return [Fraction(u, q**len(s)) for u in state[::2]]


def difference(a, b, k, r):
    x, y = even(a, k, r), even(b, k, r)
    assert x[:k] == y[:k]
    return (x[k]-y[k])/factorial(2*k)


def sign_value(s, r):
    t = 0
    for x in reversed(s):
        t = x+r*t
    return t


def verify(a, b, k, eta):
    n = len(a)
    assert n == len(b) and n % 2 == 0
    for r in [Fraction(1, 2), Fraction(-1, 2), Fraction(4, 5), Fraction(-4, 5)]:
        d = difference(a, b, k, r)
        dr = difference(a, b, k, 1/r)
        assert d
        v = even(a, 1, r)[1]
        prod = sign_value(a, r)*sign_value(a[::-1], r)
        if n == 54:
            assert r**n*dr == -r**18*d
        for tag in (1, -1):
            q = tag*r**n
            for m in (1, 2, 5):
                u = (1-q**m)/(1-q)
                t = (m-u)/(1-q)
                x, y = copies(a, m, tag), copies(b, m, tag)
                actual = difference(x, y, k, r)
                assert actual == u*d+t*(d+q*dr)
                assert even(x, 1, r)[1] == m*v + 2*tag*r*prod*t
                if tag == eta:
                    assert actual/d >= Fraction(m, 2)
                    if tag == -1:
                        assert actual/d <= 2*m
    print('verified signed repetitions of length', n, 'at order', 2*k, flush=True)


def mul(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def numerator(s, eta, m, tangent_sq):
    # At r=1/2, t=tan^2(g)=p/q, each (F,G) slot matrix scaled by 2*q
    # is integral. Apply the signed copy matrix m times by binary powering.
    p, q = tangent_sq.numerator, tangent_sq.denominator
    block = (1, 0, 0, eta)
    for x in reversed(s):
        block = mul((2*q, -x*p, 2*x*q, q), block)
    out = (1, 0, 0, 1)
    while m:
        if m & 1:
            out = mul(out, block)
        m >>= 1
        if m:
            block = mul(block, block)
    return out[0]


def peak(a, b, k, eta):
    # v and slope refer to a whole block, not a single slot.
    r = Fraction(1, 2)
    n = len(a)
    h = eta*r**n
    slope = (difference(a, b, k, r)+h*difference(a, b, k, 1/r))/(1-h)
    v = even(a, 1, r)[1] + 2*eta*r*sign_value(a, r)*sign_value(a[::-1], r)/(1-h)
    assert v > 0 and slope
    for m in (4, 16, 64, 256):
        t = 2*k/(m*v)
        p, q = t.numerator, t.denominator
        delta = numerator(a, eta, m, t)-numerator(b, eta, m, t)
        # cos(g)**(m*n) = (q/(p+q))**(m*n/2).
        den = (4*q*(p+q))**(m*n//2)
        scale = m*abs(slope)*t**k
        ratio = (abs(delta)*scale.denominator)/(den*scale.numerator)*exp(k)
        print('block', n, 'copies', m, 'observed / asymptotic peak', round(ratio, 9))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable the checks.')
    for k in range(1, 5):
        verify(*controls(k), k, 1 if k <= 2 else -1)
    verify(*SHORT, 3, -1)
    peak(*controls(2), 2, 1)
    peak(*SHORT, 3, -1)
    peak(*controls(3), 3, -1)
