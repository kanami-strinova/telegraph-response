"""Small checks of the rank calculation and the one-sided descent bound.

Python 3.10+, standard library. The rank tests are polynomial identities
in Y. The parent tests certify upper bounds by unequal integer residues.
No agreement of residues is used to infer polynomial equality.
"""
from collections import Counter
from itertools import product
from math import comb


def coefficient(j, k):
    # P_j(X) = (3-X^2-X^(-2)) P_{j-1}(X^3). Exactly one of the
    # three shifts contributes, as their residues modulo 3 are distinct.
    if not j:
        return int(k == 0)
    shift = (0, -2, 2)[k % 3]
    return (3 if shift == 0 else -1)*coefficient(j-1, (k-shift)//3)


def rank():
    for j in range(2, 21):
        n = 3**j
        m = n//3
        # Four distinct samples suffice for degree at most three in Y.
        for y in (-2, -1, 1, 2):
            q = y*(-1)**j
            a = [coefficient(j, k)-y*coefficient(j, n-k) for k in range(1, 6)]
            assert a == [-q, -m, 3*q, m//3, -q]
            rows = [a[i:i+3] for i in range(3)]
            (u, v, w), (b, c, d), (r, s, t) = rows
            det = u*(c*t-d*s)-v*(b*t-d*r)+w*(b*s-c*r)
            assert 9*det == -216*q**3-8*m**2*q
    print("Five coefficients and determinant checked for 2 <= j <= 20")


def gap(s, turns):
    for e in turns:
        s = tuple(a*x for a in (1, e, -1) for x in s)
    return s


def expand(rows, turns):
    return tuple(x for row in rows for x in gap(row, turns))


def edge_rows(s, order, x, modulus=None):
    # Signed subsets of path edges, split by whether the final edge
    # is absent or present. A new run raises the power of z by one.
    off = [1]+[0]*order
    on = [0]*(order+1)
    for p, q in zip(s, s[1:]):
        edge = p*q*x
        for j in range(order, 0, -1):
            off[j], on[j] = off[j]+on[j], edge*(on[j]+off[j-1])
            if modulus:
                off[j] %= modulus
                on[j] %= modulus
    values = tuple(a+b for a, b in zip(off, on))
    return tuple(v % modulus for v in values) if modulus else values


def exact(s, order):
    # Unique signed digits for differences through the requested order.
    width = (4*max(comb(len(s), 2*j) for j in range(order+1))).bit_length()
    return edge_rows(s, order, 1 << width)


def sample(rows, turns, order):
    assert len(turns) >= len(rows)+2
    return edge_rows(expand(rows, turns), order, 17, 2**61-1)


def check(base, choices, k):
    # For each family the base rows are copies, reversals or negations
    # of a single word. Hence they agree at *all* orders.
    a = base[0]
    assert all(u in (a, a[::-1]) or tuple(-x for x in u) in (a, a[::-1])
               for u in base)
    key = exact(a, k)
    values = {v: exact(v, k) for v in choices}
    original = sample(base, (1, -1, -1, 1, -1), k+1)
    counts = Counter()
    for rows in product(choices, repeat=3):
        if all(values[v] == key for v in rows):
            continue
        assert all(values[v][:k] == key[:k] for v in rows)
        other = sample(rows, (-1, 1, -1, 1, 1), k+1)
        # A discrepancy at z^j certifies parent order at most j.
        assert original != other
        counts[next(i for i in range(1, k+2) if original[i] != other[i])] += 1
    print("Row length", len(a), "child minimum", k,
          "certified upper bounds on parent order (frequency)", dict(counts))
    return counts


def parents():
    p, q = (1, 1, -1), (1, -1, -1)
    assert check((p, q, p), list(product((1, -1), repeat=3)), 1) == {1: 448}
    # Flip the digit between the two axes of a 3 x 3 sign array.
    rows = ((1, 1, 1), (1, 1, 1), p)
    a, b = (expand(rows, (e,)) for e in (1, -1))
    assert exact(a, 1) == exact(b, 1) and exact(a, 2) != exact(b, 2)
    # The two constant triples formed from b and its reversal also
    # preserve the parent's autocorrelation by the tensor product rule.
    assert check((a, a, a), (a, a[::-1], b, b[::-1]), 2) == {1: 54, 2: 2}

    # Add a least significant digit whose orientation varies by row.
    # The sign polynomials of the two parents have the same residual
    # factor after removing S_a(x^3) or S_b(x^3) and the gap factor.
    # Thus parent autocorrelations agree, even for nonconstant triples.
    u, v = [tuple(tuple(t*y for t in s for y in h) for h in (p, q))
            for s in (a, b)]
    assert exact(u[0], 40) == exact(u[1], 40)
    assert exact(v[0], 40) == exact(v[1], 40)
    assert exact(u[0], 1) == exact(v[0], 1) and exact(u[0], 2) != exact(v[0], 2)
    for mask in ((0, 0, 1), (0, 1, 0), (0, 1, 1)):
        left = sample(tuple(u[i] for i in mask), (1, -1, -1, 1, -1), 3)
        right = sample(tuple(v[i] for i in mask), (-1, 1, -1, 1, 1), 3)
        assert left[:2] == right[:2] and left[2] != right[2]
    print("Row length 81, three nonconstant triples separated at order 2 in z")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    rank()
    parents()
