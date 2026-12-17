"""High-precision direct subtraction of two physical products.

Input r = sign/2.  Get V and D separately by multiplying the original
transfer matrices as integer polynomials modulo z^(k+1), scaled by 2.
Neither calculation uses a special recursion for the difference.
"""
from functools import lru_cache
from mpmath import mp


def pair(k):
    u, v = (-1, 1, -1, 1), (1, -1, -1, 1)
    for j in range(2, k + 1):
        if j == k:
            u, v = u[::-1], v[::-1]
        a, b = tuple(-x for x in u), tuple(-x for x in v)
        u, v = u+u+a+v+v+b, a+u+u+b+v+v
    return u, v


def both(words, alphabet, multiply):
    # Reuse a subproduct only if its entire binary input agrees.
    @lru_cache(maxsize=None)
    def prod(w):
        if len(w) == 1:
            return alphabet[w[0]]
        step = len(w)//6 if len(w) % 6 == 0 else 1
        y = prod(w[:step])
        for i in range(step, len(w), step):
            y = multiply(y, prod(w[i:i+step]))
        return y
    return tuple(prod(w) for w in words)


def exact(words, k, sign):
    # Coefficients of 2 * [[1,s*z],[r*s,r]].
    zero = (0, 0, 0, 0)
    base = {s: [(2, 0, sign*s, sign), (0, 2*s, 0, 0)] +
            [zero]*(k-1) for s in (1, -1)}
    def multiply(a, b):
        result = []
        for h in range(k+1):
            e = f = g = i = 0
            for j in range(h+1):
                p, q, u, v = a[j]
                P, Q, U, V = b[h-j]
                e += p*P + q*U
                f += p*Q + q*V
                g += u*P + v*U
                i += u*Q + v*V
            result.append((e, f, g, i))
        return result
    x, y = both(words, base, multiply)
    assert all(x[j][0] == y[j][0] for j in range(k))
    n = len(words[0])
    return (n << n) + 2*x[1][0], x[k][0] - y[k][0]


def audit(k, sign):
    words = pair(k)
    n = len(words[0])
    vv, dd = exact(words, k, sign)
    assert dd
    digits = max(90, int((n-abs(dd).bit_length())*.302)+100)
    def physical(precision):
        with mp.workdps(precision):
            r = mp.mpf(sign)/2
            V, D = mp.ldexp(mp.mpf(vv), -n), mp.ldexp(mp.mpf(dd), -n)
            t2 = 10*k/(3*V)
            g = mp.atan(mp.sqrt(t2))
            a, b = mp.cos(g), mp.j*mp.sin(g)
            mats = {s: mp.matrix([[a, s*b], [r*s*b, r*a]]) for s in (-1,1)}
            A, B = both(words, mats, lambda x, y: x*y)
            diff = A[0,0] - B[0,0]
            assert mp.sign(diff) == (-1)**k*mp.sign(D)
            pred = abs(D)*(t2/mp.e)**k
            return tuple(mp.nstr(x, 19) for x in
                         (V, g, diff, pred, abs(diff)/pred))
    result = physical(digits)
    assert result == physical(digits+70)
    print(k, sign/2, n, digits, *result, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print("k r n dps V g difference prediction ratio")
    for k in range(2,7):
        for sign in (1,-1):
            audit(k,sign)
