"""Exact check by packed integer evaluation of the signed edge-subset sum.

The full coefficients of r are retained. With j runs on n-1 edges there
are binomial(n,2*j) subsets. Each contributes one sign, so the absolute
value of each coefficient of a difference is at most twice this number.
A base B greater than four times this bound on a single word permits
unique balanced decoding. Uses only Python 3.10+ and the standard library.
"""
from math import comb, factorial

from paths import even_moments
from uniform import controls


def step(u, v):
    a, b = tuple(-t for t in u), tuple(-t for t in v)
    return u+u+a+v+v+b, a+u+u+b+v+v


def rows(s, k, w):
    """Values [z^j]F_s(B,z), B=2^w, by whether the last edge is used."""
    off, on = [1]+[0]*k, [0]*(k+1)
    for a, b in zip(s, s[1:]):
        for j in range(k, 0, -1):
            off[j], on[j] = off[j]+on[j], (a*b*(on[j]+off[j-1])) << w
    return [x+y for x, y in zip(off, on)]


def decode(x, n, w):
    base = 1 << w
    out = []
    for _ in range(n):
        rem = x & (base-1)
        digit = rem-base if rem >= base//2 else rem
        out.append(digit)
        x = (x-digit) >> w
    assert x == 0
    return out


def poly(coeffs, w):
    h = 0
    for b in reversed(coeffs):
        h = (h << w)+b
    return h


def leading(a, b, j, w):
    n = len(a)
    assert n == len(b) == 4*6**(j-1)
    assert sum(a) == sum(b) == 0
    assert (1 << w) > 4*max(comb(n, 2*i) for i in range(j+1))
    f, g = rows(a, j, w), rows(b, j, w)
    assert f[:-1] == g[:-1] and f[-1] != g[-1]
    return decode(f[-1]-g[-1], n, w)


def reduce8(c):
    """Remainder modulo r^8 + r^4 - 1, coefficients in increasing order."""
    h = list(c)
    for i in range(len(h)-1, 7, -1):
        h[i-8] += h[i]
        h[i-4] -= h[i]
    return tuple(h[:8])


def exceptional(a, b, w):
    """Two ordinary steps without the final input reversal."""
    n = len(a)
    assert n == len(b) == 144 and (1 << w) > 4*comb(n, 10)
    out = [reduce8(decode(x-y, n, w)) for x, y in zip(rows(a, 5, w), rows(b, 5, w))]
    assert all(not any(t) for t in out[:5])
    assert out[5][0] == -12578734080
    for j, (left, right) in enumerate(zip(even_moments(a, 5), even_moments(b, 5))):
        rem = reduce8([x-y for x, y in zip(left, right)])
        assert rem == tuple(factorial(2*j)*c for c in out[j])
    print("144 slots without the reversal, order 10 at r^8+r^4-1=0:", out[5])


def audit():
    stop = 5
    length = 4*6**(stop-1)
    w = (4*comb(length, 2*stop)).bit_length()+1
    base = 1 << w
    u, v = (-1, 1, -1, 1), (1, -1, -1, 1)
    d = -2*base*(1-base)**2
    skew = d*(1-base**4)
    for j in range(1, stop+1):
        a, b = (u, v) if j == 1 else step(u[::-1], v[::-1])
        assert (a, b) == controls(j)
        out = leading(a, b, j, w)
        if j > 1:
            n = len(u)
            h = poly(u[::-1], w)*poly(v, w)
            hr = poly(u, w)*poly(v[::-1], w)
            factor = (-4*skew) << ((n+1)*w)
            d, ordinary = factor*hr, factor*h
            skew = factor*(h+(hr << (6*n*w)))
            u, v = step(u, v)
            co = leading(u, v, j, w)
            assert co == decode(ordinary, len(u), w)
            assert skew == ordinary-(poly(co[::-1], w) << ((len(u)+1)*w))
            if j == 3:
                assert not any(reduce8(co)) and any(reduce8(out))
                exceptional(u, v, w)
        assert out == decode(d, len(a), w)
        print("order", 2*j, "length", len(a), "leading nonzeros", sum(x != 0 for x in out))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    audit()
