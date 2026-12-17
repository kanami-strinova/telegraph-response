"""Checks for quadratic amplification of telegraph separation order.

Python 3.10+, standard library. Run from the repository root with
    python doubling_checks.py
The exact checks expand the four-cell identity over a polynomial ring
and use the separate integer edge-subset recursion on short words.
For large cases only truncated transfer matrices are computed. A zero
residue at one correlation cannot establish a polynomial identity.

A cell is L(L(T)) on the first side and R(L(T)) on the second.
Read T = X, Y, reverse(Y), reverse(X), multiplying the last two
cells by eta. The eta = -1 variant is balanced for any pair.
"""

from collections import Counter
from functools import lru_cache, reduce
from itertools import product

from depth_checks import edges


def negate(word):
    return tuple(-v for v in word)


def L(word):
    return word + word + negate(word)


def R(word):
    return negate(word) + word + word


def lift(x, y):
    return L(x) + L(y), R(x) + R(y)


def double(x, y, eta=-1):
    assert len(x) == len(y) and eta in (1, -1)
    tail = (y[::-1], x[::-1])
    if eta == -1:
        tail = tuple(map(negate, tail))
    return tuple(sum((op(L(t)) for t in (x, y) + tail), ()) for op in (L, R))


SHORT = ((1, 1), (1, -1))
BALANCED = ((-1, 1, -1, 1), (1, -1, -1, 1))


def recipe(k):
    """Steps in the binary expansion of k+1 from a first difference at 1."""
    if k < 1:
        raise ValueError("k must be positive")
    bits = bin(k+1)[2:]
    if bits[1] == '1':
        yield 'lift'
    for bit in bits[2:]:
        yield 'double'
        if bit == '1':
            yield 'lift'


def words(k, seed=BALANCED, eta=-1):
    """Materialize only small examples. Repeated doubles multiply length by 36."""
    x, y = seed
    for step in recipe(k):
        x, y = double(x, y, eta) if step == 'double' else lift(x, y)
    return x, y


class Poly(dict):
    """Integral polynomial with sorted tuples of variable names as monomials."""

    def __neg__(self):
        return Poly({m: -v for m, v in self.items()})

    def __add__(self, other):
        out = Poly(self)
        for m, v in other.items():
            out[m] = out.get(m, 0) + v
            if not out[m]:
                del out[m]
        return out

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        out = Counter()
        for m, v in self.items():
            for n, w in other.items():
                out[tuple(sorted(m+n))] += v*w
        return Poly({m: v for m, v in out.items() if v})


def variables(names):
    return tuple(Poly({(name,): 1}) for name in names.split())


def mul(m, n):
    a, b, c, d = m
    e, f, g, h = n
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def signed(m):
    a, b, c, d = m
    return a, -b, -c, d


def symbolic():
    a, b, c, d = t = variables("a b c d")
    delta = a*d-b*c
    e = d*d-a*a
    diagonals = (a*a*a-d*b*c, d*d*d-a*b*c)
    for side, cells in enumerate(((t, t, signed(t)), (signed(t), t, t))):
        result = reduce(mul, cells)
        assert result[::3] == diagonals
        sign_e = e if side == 0 else -e
        assert result[1:3] == (b*(delta+sign_e), c*(delta-sign_e))

    # Conjugate the slot matrix so b and c are scaled by sqrt(x)
    # and 1/sqrt(x), respectively. Reversal then transposes.
    ax, dx, ay, dy = variables("aC dC aD dD")
    bx, cx, by, cy = variables("bX cX bY cY")
    ex, ey, ea, eb = variables("EX EY EA EB")
    v, w = variables("delta delta3")

    def cell(first, mirrored, right, eta):
        a, d, b, c, inner, outer = ((ax, dx, bx, cx, ex, ea) if first else
                                     (ay, dy, by, cy, ey, eb))
        if mirrored:
            b, c = c, b
            if eta < 0:
                b, c = -b, -c
        if right:
            outer = -outer
        return a, b*(v+inner)*(w+outer), c*(v-inner)*(w-outer), d

    for eta in (1, -1):
        def entry(right):
            matrices = (cell(j in (0, 3), j >= 2, right, eta) for j in range(4))
            return reduce(mul, matrices)[0]
        middle = cy*ay + (by if eta > 0 else -by)*dy
        target = Poly({(): 4})*v*w*(ex-ey)*(ea-eb)*ax*bx*middle
        assert entry(False)-entry(True) == target
    print("Exact polynomial expansion passed for L, R and both four-cell signs")


def exact_words():
    checked = 0
    # All seed pairs through length three, including identical responses.
    for n in range(1, 4):
        seeds = list(product((1, -1), repeat=n))
        for x, y in product(seeds, repeat=2):
            order = next((i for i, (p, q) in enumerate(zip(edges(x, n//2),
                                                          edges(y, n//2)))
                          if p != q), None)
            for eta in (1, -1):
                u, v = double(x, y, eta)
                assert len(u) == len(v) == 36*n
                if eta < 0:
                    assert sum(u) == sum(v) == 0
                # A complete edge polynomial is checked for each output.
                p, q = edges(u, len(u)//2), edges(v, len(v)//2)
                actual = next((i for i, (a, b) in enumerate(zip(p, q))
                               if a != b), None)
                assert actual == (None if order is None else 2*order+1)
                checked += 1
    for k in (1, 2, 3, 4):
        x, y = words(k)
        assert sum(x) == sum(y) == 0
        a, b = edges(x, k), edges(y, k)
        assert a[:-1] == b[:-1] and a[-1] != b[-1]
    print("Full integer edge comparisons:", checked)
    print("Balanced binary recipe checked over the integers through k=4")


# At one modular correlation, store matrices as (a,b,c,d) representing
# [[a,y*b],[y*c,d]]. Multiplication is polynomial convolution in z=y^2.
# Pack each coefficient into BITS bits. Every raw digit is bounded by
# 2*(LIMIT+1)*PRIME^2 so there is no carry into its neighbor.
PRIME = 2**31-1
LIMIT = 64
ROOT = 17917
BITS = 80
BASE = 1 << BITS
MASK = BASE-1
assert 2*(LIMIT+1)*PRIME**2 < BASE
ZEROS = sum(PRIME << (BITS*j) for j in range(LIMIT+1))


def truncate(v):
    total = 0
    for j in range(LIMIT+1):
        total |= ((v & MASK) % PRIME) << (BITS*j)
        v >>= BITS
        if not v:
            break
    return total


def mm(m, n):
    a, b, c, d = m
    e, f, g, h = n
    return (truncate(a*e+BASE*b*g), truncate(a*f+b*h),
            truncate(c*e+d*g), truncate(BASE*c*f+d*h))


def neg(m):
    a, b, c, d = m
    return a, ZEROS-b, ZEROS-c, d


def trans(m):
    a, b, c, d = m
    return a, c, b, d


def blocks(m):
    square = mm(m, m)
    return mm(square, neg(m)), mm(neg(m), square)


def transfer(word):
    slot = 1, ROOT, ROOT, ROOT**2 % PRIME
    return reduce(mm, (slot if sign == 1 else neg(slot) for sign in word))


def packed_check(seed, eta):
    @lru_cache(None)
    def build(k):
        if k == 1:
            return transfer(seed[0]), transfer(seed[1]), len(seed[0])
        if k % 2 == 0:
            m, n, length = build(k-1)
            return (*map(mm, blocks(m), blocks(n)), length*6)
        m, n, length = build((k-1)//2)
        left, right = trans(n), trans(m)
        if eta < 0:
            left, right = neg(left), neg(right)
        cells = [blocks(blocks(t)[0]) for t in (m, n, left, right)]
        return (*[reduce(mm, side) for side in zip(*cells)], length*36)

    max_n = 0
    for k in range(1, LIMIT+1):
        m, n, size = build(k)
        expected = len(seed[0])
        for step in recipe(k):
            expected *= 36 if step == 'double' else 6
        assert size == expected
        if k <= 4:
            assert (m, n) == tuple(map(transfer, words(k, seed, eta)))
        max_n = max(max_n, size)
        first = next((i for i in range(LIMIT+1)
                      if ((m[0]^n[0]) >> (BITS*i)) & MASK), None)
        assert first == k, (k, eta, first)
    print("Seed length", len(seed[0]), "eta", eta, "largest length", max_n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    symbolic()
    exact_words()
    print(f"Modular k=1..{LIMIT} at x={ROOT**2 % PRIME} modulo {PRIME}")
    for seed, eta in product((SHORT, BALANCED), (1, -1)):
        packed_check(seed, eta)
