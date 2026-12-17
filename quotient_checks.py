"""Exact arithmetic checks for the small-norm integral quotient lemma.

K. Fathi, How Many Strings Share a Substring Record?, Appendix A, pp. 40-42,
https://doi.org/10.5281/zenodo.25112025 . Python 3.10+, standard library.

The finite branches are checked with rational arithmetic. The tests involving
arbitrary index gaps only sample the stated range. They do not prove the
classification for infinite series or exhaust all choices of indices.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


LIMIT = 3 + Q(1, 324)


def fit(t, indices):
    """Minimum total energy of X,W with X=T*W imposed on selected rows.

    Both constant coefficients are one. For positive-degree unknowns the
    constraint matrix is [I,-H]. Solve the Gram system by row reduction,
    then return the total energy and the minimizing W without its constant.
    """
    rows = list(indices)
    h = [{i-j: c for j, c in t.items() if j < i} for i in rows]
    gram = [[Q((i == j) + sum(v*b.get(k, 0) for k, v in a.items()))
             for j, b in enumerate(h)] + [Q(t.get(rows[i], 0))]
            for i, a in enumerate(h)]
    for i, row in enumerate(gram):
        pivot = row[i]
        assert pivot > 0
        row[:] = [x/pivot for x in row]
        for j, other in enumerate(gram):
            if j != i and other[i]:
                other[:] = [x-other[i]*y for x, y in zip(other, row)]
    w = defaultdict(Q)
    for a, row in zip(h, gram):
        for k, c in a.items():
            w[k] -= c*row[-1]
    energy = 2 + sum(row[-1]**2 for row in gram) + sum(x*x for x in w.values())
    return energy, w


def prediction(t, w, index):
    return -sum(c*w.get(index-j, 0) for j, c in t.items() if j < index)


def check_prefix(prefix, cost, center, expected):
    t = dict(enumerate(prefix))
    g, w = fit(t, range(1, len(t)))
    p = prediction(t, w, len(t))
    assert (g, p) == (cost, center)
    # The next energy is g+(a-p)^2/g. The radius is at most LIMIT/2.
    assert abs(p) <= 1 and LIMIT/2 < 2
    choices = {a for a in range(-2, 3) if (a-p)**2 <= g*(LIMIT-g)}
    assert choices == expected
    for a in range(-2, 3):
        trial = t | {len(t): a}
        actual, _ = fit(trial, range(1, len(trial)))
        assert actual == g+(a-p)**2/g


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def finite_branches():
    # Inverse normalization at the first doubled index.
    for s in (-1, 1):
        check_prefix([1, s], Q(5, 2), Q(1, 2), {0, 1})
    for s, a in product((-1, 1), repeat=2):
        if a == 1:
            check_prefix([1, 0, 0, s, a, 0, 0, s*a], Q(1514, 505), Q(293, 505), set())
        else:
            check_prefix([1, 0, 0, s, a, 0, 0, s*a], Q(1538, 509), Q(257, 509), set())
        if s == -1:
            check_prefix([1, 0, s, a, 0, s*a], Q(50, 17), Q(13, 17), {1})
        else:
            check_prefix([1, 0, s, a, 0, s*a], Q(274, 89), Q(29, 89), set())
    check_prefix([1, -1, 0], Q(13, 5), Q(1, 5), {0, 1})
    check_prefix([1, -1, 0, 1], Q(37, 13), Q(-10, 13), {-1})
    g = Q(106, 37)
    check_prefix([1, -1, 0, 1, -1], g, Q(7, 37), {0})
    check_prefix([1, -1, 0, 0], Q(34, 13), Q(1, 13), {0, 1})
    check_prefix([1, -1, 0, 0, 1], Q(50, 17), Q(-13, 17), {-1})
    check_prefix([1, -1, 0, 0, 1, -1], Q(74, 25), Q(7, 25), {0})
    check_prefix([1, -1, 0, 0, 1, -1, 0], Q(221, 74), Q(3, 37), {0})
    check_prefix([1, -1, 0, 0, 1, -1, 0, 0], Q(1321, 442), Q(163, 221), set())
    check_prefix([1, -1, 0, 0, 0], Q(89, 34), Q(1, 34), {0, 1})
    check_prefix([1, -1, 0, 0, 0, 1], Q(265, 89), Q(-68, 89), {-1})
    check_prefix([1, -1, 0, 0, 0, 1, -1], Q(794, 265), Q(83, 265), set())

    # Check both candidate continuations and the numerical uniqueness tests.
    v = [1, Q(3, 4), Q(1, 4)]
    assert sum(x*x for x in mul([1, -1], v)+mul([1, -1, 1], v)) == 3
    u = Q(50, 17)
    assert u*(LIMIT-u) < Q(1, 4)
    assert Q(14, 5)*(LIMIT-Q(14, 5)) < 1
    x = [1, Q(-1, 2), Q(-1, 10), Q(1, 5), Q(-1, 10)]
    cost = sum(c*c for c in x+mul([1, 1, 1], x))
    assert cost == Q(29, 10)
    a, b = g*(LIMIT-g), g*(cost-g)
    assert a+b < 1 and 4*a*b < (1-a-b)**2  # sqrt(a)+sqrt(b)<1


def sparse_rows(m, n, s, a):
    """Check the short least-energy estimates before the mixed term."""
    t = {0: 1, m: s, n: a}
    rows = [m, n, n-m] if n < 2*m else [m, 2*m, n, n-m]
    g, w = fit(t, rows)
    if n < 2*m:
        assert g == 2+Q(9, 10)
        assert 4*(LIMIT-g) < Q(65, 100)**2
        for i in range(n+1, m+n):
            assert prediction(t, w, i) == Q(i == 2*m, 2)+Q(s*(i == 2*n-m), 5)
        assert prediction(t, w, m+n) == Q(9*s*a, 10)
    else:
        assert g == 2+Q(39, 40)
        assert 4*(LIMIT-g) < Q(34, 100)**2
        for i in range(n+1, m+n):
            assert abs(prediction(t, w, i)) <= Q(1, 5)+Q(1, 8)
        assert prediction(t, w, m+n) == Q(31*s*a, 40)


def contradiction(m, n, s, a):
    """Rebuild the row combination and check its strict norm obstruction."""
    r = n-m
    if n < 2*m:
        rows = [m, n, 2*m, r, m-r, n+r, n+m]
        v = [10*s, 7*a, -3, -3*s*a, 2*a, -s, s*a]
        target = (18, 323)
    elif n < 3*m:
        rows = [m, 2*m, n, n-m, n+m, 3*m, n-2*m]
        v = [10*s, -4, 6*a, -2*s*a, s*a, s, 2*a]
        target = (17, 288)
    else:
        rows = [m, 2*m, n, n-m, n+m, 3*m]
        v = [7*s, -3, 4*a, -s*a, s*a, s]
        target = (12, 143)
    assert len(rows) == len(set(rows))
    t = {0: 1, m: s, n: a, m+n: s*a}
    coeff = defaultdict(int)
    for i, x in zip(rows, v):
        for j, c in t.items():
            if j < i:
                coeff[i-j] += c*x
    b = sum(t.get(i, 0)*x for i, x in zip(rows, v))
    norm = sum(x*x for x in v)+sum(y*y for y in coeff.values())
    assert (b, norm) == target
    assert b*b > (LIMIT-2)*norm


def sample(last=16):
    counts = [0, 0, 0]
    for m in range(1, last+1):
        for n in range(m+1, 8*m):
            if n in (2*m, 3*m, 4*m, 5*m):
                continue
            for s, a in product((-1, 1), repeat=2):
                sparse_rows(m, n, s, a)
                if m in (2*(n-m), 3*(n-m)):
                    continue
                contradiction(m, n, s, a)
                counts[(n >= 2*m)+(n >= 3*m)] += 1
    print(f"Sampled 1 <= m <= {last}, m < n < 8m. Three obstruction counts: {counts}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    finite_branches()
    print("Finite prefix costs, predictions, admissible extensions and margins passed.")
    sample()
