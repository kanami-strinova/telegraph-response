"""Crossing chains, tested from their sign tables. Python 3.10+, stdlib.

Digits are numbered from zero, least significant first. A matrix is
indexed by the high digit (row) and low digit (column). The short
checks retain all x coefficients through the predicted first difference.
The larger checks use a nonzero residue only as a separation witness.
Use --all-orientations to compare all 4,896 oriented pairs at length 243.
"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb


PLUS = (1, 1, -1)
MINUS = (1, -1, -1)
FIRST = ((1, 1, 1), (1, 1, 1), PLUS)
NEXT = (PLUS, PLUS, MINUS)


def reverse(a):
    return tuple(tuple(a[2][2]*x for x in row[::-1]) for row in a[::-1])


def ac(a):
    return tuple(sum(a[i][j]*a[i+p][j+q] for i in range(3-p)
                     for j in range(3) if 0 <= j+q < 3)
                 for p in range(3) for q in range(-2, 3))


def lags(row):
    a, b, c = row
    return a*b+b*c, a*c


def families():
    groups = defaultdict(list)
    for tail in product((1, -1), repeat=8):
        s = (1,)+tail
        a = (s[:3], s[3:6], s[6:])
        groups[ac(a)].append(a)
    starts, steps = [], []
    for group in groups.values():
        a = group[0]
        if a == reverse(a) or all(row in (a[0], tuple(-x for x in a[0]))
                                  for row in a):
            continue
        assert group == [a, reverse(a)]
        if len(set(map(lags, a))) > 1:
            starts.append(a)
        else:
            # Choose U,U,V or U,V,U up to row signs. In the second
            # pattern choose the representative with first row h_+.
            for b in group:
                e, f, g = (row[0]*row[1] for row in b)
                if e == f != g or (e == g != f and e == 1):
                    steps.append(b)
    assert len(starts) == len(set(map(ac, starts))) == 102
    assert len(steps) == len(set(map(ac, steps))) == 12
    return starts, steps


def endpoints(places):
    # l_1, l_2, h_1, l_3, h_2, ..., l_t, h_{t-1}, h_t
    lows = places[:1]+places[1:-1:2]
    highs = places[2::2]+places[-1:]
    return list(zip(lows, highs))


def word(turns, places, tables):
    # Form each sign directly, without the recursive construction.
    pairs = [(3**i, 3**j, table) for (i, j), table in zip(endpoints(places), tables)]
    free = [(3**i, (1, e, -1)) for i, e in enumerate(turns) if i not in places]
    out = []
    for u in range(3**len(turns)):
        sign = 1
        for a, b, table in pairs:
            sign *= table[u//b % 3][u//a % 3]
        for a, h in free:
            sign *= h[u//a % 3]
        out.append(sign)
    return out


def first_term(a):
    # Coefficients of x and x^2 in the two adjacent row contributions.
    u = v = 0
    for p, q in zip(a, a[1:]):
        b, c = lags(p)
        d, e = lags(q)
        u += p[2]*q[0]*(b-d)
        v += p[2]*q[0]*(c-e)+(p[2]*q[1]+p[1]*q[0])*(b-d)
    assert u or v
    return (1, u) if u else (2, v)


def predict(size, places, tables, last):
    # Predict the least x degree and signed coefficient for a single
    # change from h_+ to h_- at digit last, with the other digits fixed.
    pairs = endpoints(places)
    low, high = pairs[0]
    selectors = [i for i, j in pairs[1:]]+[last]
    previous = selectors[0]
    d, c = first_term(tables[0])
    degree = 3**previous+3**low*(d-1)+2
    c *= 4*(-1)**(high-low-1)*3**(previous-low-1)
    end = tables[0][2][2]*(-1)**(high-1)
    for (_, upper), a, j in zip(pairs[1:], tables[1:], selectors[1:]):
        before, after = j-high-1, upper-j-1
        assert min(before, after) >= 0
        sigma, tau = a[1][0], a[2][0]
        e, f, g = (row[0]*row[1] for row in a)
        degree += 3**j+1
        c *= -4*sigma*e*3**before*(-1)**(before+after)*end
        if e == f != g:
            c *= tau
        else:
            assert e == g != f
            if tau == 1:
                degree += 3**previous
                c *= -4*e
            else:
                c *= 2
        end *= tau*(-1)**(before+after+1)
        high, previous = upper, j
    return degree, c*3**(size-high-1)


def edges(s, order, width=None):
    # With j runs of selected edges, use a[j], b[j] for sums ending
    # in an unselected, respectively selected, edge. No matrix formula
    # or assumptions about digit positions enter this calculation.
    a, b = [1]+[0]*order, [0]*(order+1)
    modulus = 2**61-1
    for p, q in zip(s, s[1:]):
        sign = p*q
        for j in range(order, 0, -1):
            if width:
                a[j], b[j] = a[j]+b[j], sign*((a[j-1]+b[j]) << width)
            else:
                a[j], b[j] = (a[j]+b[j]) % modulus, 17*sign*(a[j-1]+b[j]) % modulus
    result = tuple(x+y for x, y in zip(a, b))
    return result if width else tuple(x % modulus for x in result)


def check(turns, places, tables, modular=False):
    size = len(turns)
    t = len(tables)
    assert len(places) == 2*t and tuple(sorted(set(places))) == places
    assert 0 <= places[0] < places[-1] < size
    gap = range(places[-2]+1, places[-1])
    assert gap
    n = 3**size
    # A difference at z^j has coefficients bounded by 2*binom(n,2j).
    # Thus B=2^width permits unique signed digits, including for ties.
    width = None if modular else (4*comb(n, 2*t+2)).bit_length()
    rows = {}
    for bits in product((1, -1), repeat=len(gap)):
        signs = list(turns)
        for i, e in zip(gap, bits):
            signs[i] = e
        rows[bits] = edges(word(signs, places, tables), t+1, width)
    assert len({values[:-1] for values in rows.values()}) == 1
    assert len({values[-1] for values in rows.values()}) == 2**len(gap)
    if modular:
        return
    for u, v in combinations(rows, 2):
        j = next(i for i, a, b in zip(gap, u, v) if a != b)
        degree, c = predict(size, places, tables, j)
        delta = rows[u][-1]-rows[v][-1]
        assert (delta-(c << (width*degree))) % (1 << (width*(degree+1))) == 0
    return next(iter(rows.values()))[1]


def compact(a, b):
    # Compare every coefficient through z^3 directly in the compact
    # example. No formula for the first nonzero term enters this test.
    B = 1 << 60
    results = []
    for e in (1, -1):
        s = word((1, 1, 1, e, 1), (0, 1, 2, 4), (a, b))
        results.append(edges(s, 3, 60))
    left, right = results
    assert left[:3] == right[:3] and left[3] != right[3]
    if (a, b) == (FIRST, NEXT):
        assert (left[3]-right[3]) % B**34 == 32*B**33
    return left[1]


def run(all_orientations=False):
    starts, steps = families()
    compact(FIRST, NEXT)
    print("Length 243 example: first term at z^3 is 32*x^33")
    if all_orientations:
        keys = set()
        for a, b in product(starts, steps):
            key, = {compact(u, v) for u in (a, reverse(a)) for v in (b, reverse(b))}
            assert key not in keys
            keys.add(key)
        assert len(keys) == 1224
        print("All 4,896 orientations passed, in 1,224 autocorrelation classes")
    types = Counter()
    seen = set()
    for a, b in product(starts, steps):
        seen.add(check((1,)*5, (0, 1, 2, 4), (a, b)))
        types[first_term(a)[0], b[0][1] == b[1][0]*b[1][1]] += 1
    assert len(seen) == 102*12
    print("Length 243, exact checks by first degree and repeated initial row:", dict(types))
    # All placements of one nonadjacent pair. Orientations outside
    # the final gap alternate. The packing width is fixed within t.
    seen = set()
    for a in starts:
        for i in range(3):
            for j in range(i+2, 5):
                seen.add(check((1, -1, 1, -1, 1), (i, j), (a,)))
    assert len(seen) == 102*6
    print("Length 243, all 102 starts at each of six placements")
    for b in steps:
        check((1,)*7, (0, 2, 4, 6), (FIRST, b))
    for a in (starts[0], starts[-1]):
        check((1, -1, 1, -1, 1, -1, 1), (0, 1, 2, 6), (a, steps[-1]))
    for b in (NEXT, (PLUS, MINUS, PLUS), (PLUS, MINUS, tuple(-x for x in PLUS))):
        check((1,)*7, (0, 1, 2, 3, 4, 6), (FIRST, NEXT, b))
    print("Length 2187, separated pairs, three final digits and chains of three pairs")
    for size, places, tables in (
            (9, (0, 1, 2, 3, 4, 5, 6, 8), (FIRST, NEXT, NEXT, NEXT)),
            (11, (0, 2, 4, 6, 8, 10), (FIRST, NEXT, NEXT)),
            (11, (0, 1, 2, 3, 4, 5, 6, 7, 8, 10), (FIRST, NEXT, NEXT, NEXT, NEXT))):
        check(tuple((-1)**i for i in range(size)), places, tables, modular=True)
        print("Length", 3**size, "distinct residues at z degree", len(tables)+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-orientations", action="store_true")
    run(parser.parse_args().all_orientations)
