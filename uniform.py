"""Exact checks for the supplement. Standard library, Python 3.10+.

Use "python uniform.py" for the verification suite or "python uniform.py 3"
to print a balanced pair with first difference in order 6.
"""
from collections import defaultdict
from itertools import product
from math import factorial
from sys import argv

from paths import check, even_moments, lift, signs
from results import F_edges, printword

SEED = signs("-+-+"), signs("+--+")


def controls(k):
    """Return the output pair for order 2*k. Length is 4 * 6**(k-1)."""
    if k < 1:
        raise ValueError("k must be positive")
    u, v = SEED
    if k == 1:
        return u, v
    for _ in range(k - 2):
        u, v = lift(u, v)
    # Reverse the inputs only for the output. Never feed this pair back.
    return lift(u[::-1], v[::-1])


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, s in enumerate(a):
        if s:
            for j, t in enumerate(b):
                c[i+j] += s*t
    return c


def convolution_leading(h, kpoly, n):
    return [0] * (n + 1) + [-4*c for c in mul(h, kpoly)]


def difference(a, b, k):
    left, right = even_moments(a, k), even_moments(b, k)
    check(left[:k] == right[:k], "unexpected earlier moment difference")
    d = [x-y for x, y in zip(left[k], right[k])]
    scale = factorial(2*k)
    check(any(d) and all(x % scale == 0 for x in d), "wrong leading order")
    return [x // scale for x in d]


def aligned(a, b):
    n = max(len(a), len(b))
    return a + [0]*(n-len(a)) == b + [0]*(n-len(b))


def verify_uniform(last=4):
    u, v = SEED
    d = [0, -2, 4, -2]
    check(difference(u, v, 1) == d, "seed")
    print("order 2, 4 slots, seed verified")
    for k in range(2, last+1):
        n = len(u)
        padded = d + [0]*(2*n+1-len(d))
        kpoly = [a-b for a,b in zip(padded, reversed(padded))]
        h = mul(u[::-1], v)
        # Test the output by computing full raw moment polynomials in r.
        a, b = controls(k)
        check(len(a) == len(b) == 6*n and sum(a) == sum(b) == 0, "balance")
        actual = difference(a, b, k)
        expected = convolution_leading(h[::-1], kpoly, n)
        check(aligned(actual, expected), "output polynomial formula")
        # Check the sign witness for the next intermediate step.
        d = convolution_leading(h, kpoly, n)
        padded = d + [0]*(12*n+1-len(d))
        knew = [i-j for i,j in zip(padded, reversed(padded))]
        bracket = h + [0]*(6*n-len(h)) + h[::-1]
        check(aligned(knew, convolution_leading(bracket, kpoly, n)), "K recursion")
        u, v = lift(u, v)
        print(f"order {2*k}, {len(a)} slots, all coefficients verified")


def affine(words):
    """Translate signs by one member, then test closure under bitwise XOR."""
    codes = {sum((x < 0) << i for i,x in enumerate(s)) for s in words}
    first = min(codes)
    masks = {u ^ first for u in codes}
    return all(u ^ v in masks for u in masks for v in masks)


def verify_affine():
    count = 0
    for n in range(1, 13):
        groups = defaultdict(list)
        for tail in product((1,-1), repeat=n-1):
            s = (1,) + tail
            groups[frozenset(F_edges(s).items())].append(s)
        for words in groups.values():
            check(affine(words), "affine closure")
        count += len(groups)
    print(f"Affine closure verified for {count} classes through length 12")


if __name__ == "__main__":
    if len(argv) == 2:
        k = int(argv[1])
        if not 1 <= k <= 7:
            raise SystemExit("Select k=1..7 for terminal display. Import controls for larger k.")
        for s in controls(k):
            print(printword(s))
    else:
        verify_uniform()
        verify_affine()
