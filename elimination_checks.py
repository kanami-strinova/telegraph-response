"""Finite stress test for Section 5 of cutoff.tex (Python >= 3.10, SymPy).

The four three-slot blocks give three diagonal groups.  For each source
take one upper-right and one lower-left entry, with repetition allowed.
Compute a characteristic-zero upper bound for the dimension of the span
of all 256 products by grouping the exact lower polynomials. Certify a
matching lower bound for specific gaps by modular evaluation of direct
matrix products. This probes elimination, not the ultraproduct theorem.
"""
from collections import defaultdict
from itertools import product
from random import Random

from sympy import Matrix, Poly, symbols

PRIME = 2**61 - 1
BLOCKS = [(1, s, t) for s, t in product((1, -1), repeat=2)]
INDICES = list(product(range(4), repeat=4))
GROUP = [0, 1, 2, 1]  # +++ / ++- and +-- / +-+


def grouped_rank(tau):
    """tau = 1 or -1 for parallel phases, 0 for separate phases."""
    x, z = symbols("x z")

    def lower(s):
        a, b, c = s
        return a + b*x + c*x*x + a*b*c*x*z

    # Upper-right divided by y, lower-left divided by xy.
    b = [lower(s[::-1]) for s in BLOCKS]
    c = [lower(s) for s in BLOCKS]
    groups = defaultdict(list)
    for i, j, k, l in INDICES:
        labels = []
        for h in range(3):
            u, v, w, r = (int(GROUP[a] == h) for a in (i, j, k, l))
            e, f = v - u, r - w
            labels.append((u + v + w + r, e + tau*f) if tau else
                          (u + v + w + r, e, f))
        groups[tuple(labels)].append(Poly(b[i]*c[j]*b[k]*c[l], x, z).as_dict())

    def rank(polys):
        keys = sorted(set().union(*(p.keys() for p in polys)))
        return Matrix([[p.get(key, 0) for key in keys] for p in polys]).rank()

    return sum(rank(ps) for ps in groups.values())


def multiply(m, n):
    a, b, c, d = m
    e, f, g, h = n
    return tuple(v % PRIME for v in (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))


def signed(m, sign):
    a, b, c, d = m
    return a, sign*b, sign*c, d


def output(block, orientations, x, y):
    m = (1, 0, 0, 1)
    for sign in block:
        m = multiply(m, (1, sign*y, x*sign*y, x))
    for sign in orientations:
        m = multiply(multiply(m, signed(m, sign)), signed(m, -1))
    return m


def evaluated_rank(first, second, target):
    rng = Random(98391)
    basis = {}
    for _ in range(target + 8):
        x, y = rng.randrange(1, PRIME), rng.randrange(1, PRIME)
        h, k = ([output(block, signs, x, y) for block in BLOCKS]
                for signs in (first, second))
        row = [h[i][1]*h[j][2]*k[u][1]*k[v][2] % PRIME
               for i, j, u, v in INDICES]
        for col, pivot_row in basis.items():
            if row[col]:
                coef = row[col]
                row = [(u - coef*v) % PRIME for u, v in zip(row, pivot_row)]
        if any(row):
            col = next(i for i, v in enumerate(row) if v)
            inv = pow(row[col], -1, PRIME)
            basis[col] = [v*inv % PRIME for v in row]
    return len(basis)


def main():
    upper = {t: grouped_rank(t) for t in (1, -1, 0)}
    print("Grouped upper bounds (+, -, separate):", *upper.values())
    for g in (4, 6, 10, 20):
        first = [1 if i % 3 else -1 for i in range(g)]
        for name, tau, relative in [
            ("same", 1, [1]*g), ("opposite", -1, [-1]*g),
            ("alternating", 0, [(-1)**i for i in range(g)]),
            ("one mismatch", 0, [-1 if i == g//2 else 1 for i in range(g)]),
        ]:
            second = [s*t for s, t in zip(first, relative)]
            lower = evaluated_rank(first, second, upper[tau])
            print(f"g={g:2d}, {name:12s}  {lower} <= rank <= {upper[tau]}")
            assert lower == upper[tau]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
