"""Fourth-order tests for a pair of separated ternary digits. Python 3.10+, stdlib.

The higher digit selects a row of a 3 x 3 sign array. Gap orientations
are listed from the least to the most significant digit. The tests cover
all admissible arrays, orientations and placements of two nonadjacent
digits in words of length 3^a for 3 <= a <= 5.
"""
from collections import Counter
from itertools import combinations, product
from math import comb


def reverse(s):
    return tuple(s[-1]*x for x in reversed(s))


def arrays():
    # Select one representative under simultaneous normalized reversal.
    for tail in product((1, -1), repeat=8):
        s = (1,)+tail
        if all(s[3*i+j] == s[3*i]*s[j] for i, j in product((1, 2), repeat=2)):
            continue
        if s > reverse(s):
            yield s, reverse(s)


def row_terms(s):
    # For each consecutive pair P,Q, take the first two coefficients
    # of S_rev(P) S_Q (D_P-D_Q), with ordinary, unnormalized reversal.
    rows = s[:3], s[3:6], s[6:]
    lags = [(a*b+b*c, a*c) for a, b, c in rows]
    first = second = 0
    for i in (0, 1):
        p, q = rows[i], rows[i+1]
        (a, b), (c, d) = lags[i], lags[i+1]
        first += p[2]*q[0]*(a-c)
        second += p[2]*q[0]*(b-d)+(p[1]*q[0]+p[2]*q[1])*(a-c)
    assert (first == second == 0) == (len(set(lags)) == 1)
    return first, second


def tensor(a, b):
    return tuple(x*y for x in a for y in b)


def digits(turns):
    s = (1,)
    for sign in turns:
        s = tensor((1, sign, -1), s)
    return s


def word(s, turns):
    middle = digits(turns)
    return tuple(s[3*i+j]*x for i in range(3) for x in middle for j in range(3))


def packed(s, width):
    # Sum over subsets of edges, tracking whether the last edge is
    # absent (a) or present (b). A new run contributes z. Subscripts
    # count runs. The returned integers encode [z]F and [z^2]F at x=B.
    a1 = b1 = a2 = b2 = 0
    for p, q in zip(s, s[1:]):
        edge = p*q
        a2, b2 = a2+b2, edge*((a1+b2) << width)
        a1, b1 = a1+b1, edge*((1+b1) << width)
    return a1+b1, a2+b2


def compare(u, v, delta, terms, width, low, high):
    first, second = terms
    if not (first or second):
        assert delta == 0
        return
    i = next(j for j in range(len(u)) if u[j] != v[j])
    m = 3**i
    h = 3*m
    scale = 4*u[i]*(-1)**len(u)*m*3**high
    if low == 0:
        # Check all coefficients through degree h+3, including zeros.
        expected = scale*(first+(second << width)) << (width*(h+2))
        assert (delta-expected) % (1 << (width*(h+4))) == 0
    else:
        d = 1 if first else 2
        degree = 3**low*(h+d-1)+2
        expected = scale*(first or second) << (width*degree)
        assert (delta-expected) % (1 << (width*(degree+1))) == 0


def check(pairs, gap, low, high, seen):
    n = 3**(gap+low+high+2)
    # A coefficient of [z^j]F has magnitude at most binom(n,2j).
    # B=2^width exceeds four times this bound for j=1,2, so even
    # differences have unique signed digits in (-B/2,B/2).
    width = (4*comb(n, 4)).bit_length()
    ends = [(digits(a), digits(b)) for a in product((1, -1), repeat=low)
            for b in product((1, -1), repeat=high)]
    counts = Counter()
    for pair in pairs:
        all_ac = set()
        tables = []
        for s in pair:
            terms = row_terms(s)
            table = {}
            for u in product((1, -1), repeat=gap):
                core = word(s, u)
                # Vary both end factors independently.
                (ac, fourth), = {packed(tensor(b, tensor(core, a)), width)
                                 for a, b in ends}
                all_ac.add(ac)
                table[u] = fourth
            for u, v in combinations(table, 2):
                compare(u, v, table[u]-table[v], terms, width, low, high)
            tables.append(table)
        ac, = all_ac
        assert ac not in seen
        seen.add(ac)
        for u, value in tables[0].items():
            assert value == tables[1][tuple(-x for x in u)]
        counts[len(set(tables[0].values()))] += 1
    assert counts == {1: 12, 2**gap: 102}
    print(f"Gap {gap}, low {low}, high {high}, length {n},",
          "distinct fourth-order polynomials per class (frequency):", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    pairs = list(arrays())
    assert len(pairs) == 114
    degrees = Counter(1 if a else 2 if b else 0
                      for pair in pairs for a, b in map(row_terms, pair))
    assert degrees == {0: 24, 1: 180, 2: 24}
    print("Admissible arrays by first nonzero degree (0 for neither):", dict(degrees))
    for size in (3, 4, 5):
        # All placements for this size use the same packing width.
        seen = set()
        for gap in range(1, size-1):
            for low in range(size-gap-1):
                check(pairs, gap, low, size-2-gap-low, seen)
        assert len(seen) == 114*comb(size-1, 2)
