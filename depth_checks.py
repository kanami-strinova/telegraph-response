"""Independent finite checks for the matched-pair depth formula.

Python 3.10+, standard library. Slots are indexed least-significant
ternary digit first. A pair (l,q,T) supplies T[digit_q][digit_l].
An unpaired digit supplies a three-letter factor. Only h_+ and h_-
are exchanged. The exact checks use edge subsets. Large examples
use polynomial transfer matrices with a modular correlation and
truncation in z. A nonzero residue certifies a difference, whereas
zero residues alone cannot prove a polynomial identity.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import inf, prod
from random import Random


SIGNS = (1, -1)
ROWS = tuple(product(SIGNS, repeat=3))
H = ((1, 1, -1), (1, -1, -1))
PRIME = 2**61 - 1
X = 17917
K = 6


def normalized(word):
    return tuple(word[0]*u for u in word)


def lag_pair(row):
    a, b, c = row
    return a*b+b*c, a*c


def equal_rows(table):
    return len({lag_pair(row) for row in table}) == 1


def tables():
    good, bad = [], []
    for tail in product(SIGNS, repeat=8):
        s = (1,) + tail
        t = (s[:3], s[3:6], s[6:])
        if len({normalized(row) for row in t}) == 1 or s == normalized(s[::-1]):
            continue
        # At x=2, test the determinant after multiplying by 16.
        # f and r are f_i(2) and 4 f_i(1/2), respectively.
        f = [a+2*b+4*c for a, b, c in t]
        r = [4*a+2*b+c for a, b, c in t]
        delta = r[0]*f[1] - r[1]*f[2]
        star = f[0]*r[1] - f[1]*r[2]
        norm = r[0]*f[0] - r[2]*f[2]
        assert delta*star != norm**2, t
        (good if equal_rows(t) else bad).append(t)
    assert (len(good), len(bad)) == (24, 204)
    return good, bad


def predicted(pairs, changes):
    @lru_cache(None)
    def depth(j):
        return min((1 + depth(l) if equal_rows(t) else 1
                    for l, q, t in pairs if l < j < q), default=inf)

    return 1 + min(depth(j) for j in changes)


def flip(factors, changes):
    out = list(factors)
    for j in changes:
        assert factors[j] in H
        out[j] = (1, -factors[j][1], -1)
    return out


def expand(pairs, factors):
    out = []
    for i in range(3**len(factors)):
        digits = [(i // 3**j) % 3 for j in range(len(factors))]
        s = prod(t[digits[q]][digits[l]] for l, q, t in pairs)
        out.append(s*prod(f[digits[j]] for j, f in enumerate(factors) if f))
    return out


def edges(word, order):
    # For each run count, keep coefficients of x^m according to
    # whether the last edge was absent (a) or present (b).
    n = len(word)
    a = [[0]*n for _ in range(order+1)]
    b = [[0]*n for _ in range(order+1)]
    a[0][0] = 1
    for pos in range(1, n):
        factor = word[pos-1]*word[pos]
        for runs in range(order, -1, -1):
            ar, br = a[runs], b[runs]
            lower = a[runs-1]
            for j in range(pos, 0, -1):
                ar[j] += br[j]
                br[j] = factor*(br[j-1] + (lower[j-1] if runs else 0))
    return [[u+v for u, v in zip(c, d)] for c, d in zip(a, b)]


# A transfer matrix is stored as (a,b,c,d) representing
# [[a, y*b], [y*c, d]], z=y^2. Each polynomial is packed in base
# 2^128. At most 2*(K+1) products of bounded coefficients contribute
# to any digit, so ordinary multiplication has no cross-digit carries.
BITS = 128
BASE = 1 << BITS
MASK = BASE - 1
assert 2*(K+1)*PRIME**2 < BASE


def reduce_poly(v):
    result = 0
    for i in range(K+1):
        result |= ((v & MASK) % PRIME) << (BITS*i)
        v >>= BITS
    return result


def signed(m, s):
    if s == 1:
        return m
    # Digitwise negation, allowing PRIME as a representative of zero.
    a, b, c, d = m
    zeros = sum(PRIME << (BITS*i) for i in range(K+1))
    return a, zeros-b, zeros-c, d


def multiply(m, n):
    a, b, c, d = m
    e, f, g, h = n
    return (reduce_poly(a*e+BASE*b*g), reduce_poly(a*f+b*h),
            reduce_poly(c*e+d*g), reduce_poly(BASE*c*f+d*h))


def evaluate(pairs, factors):
    closing = {q: (l, t) for l, q, t in pairs}

    @lru_cache(None)
    def solve(data):
        if not data:
            return 1, 1, X, X
        j = len(data)-1
        if j in closing:
            l, table = closing[j]
            a, b, c = [solve(data[:l] + (row,) + data[l+1:-1])
                       for row in table]
        else:
            lower = solve(data[:-1])
            a, b, c = [signed(lower, s) for s in data[-1]]
        return multiply(multiply(a, b), c)

    result = solve(tuple(factors))[0]
    solve.cache_clear()
    return [(result >> (BITS*i)) & MASK for i in range(K+1)]


def check(pairs, factors, changes, exact=False):
    expected = predicted(pairs, changes)
    assert changes and (expected == inf or expected <= K)
    outputs = []
    for data in (factors, flip(factors, changes)):
        coeffs = evaluate(pairs, data)
        if exact:
            n = 3**len(data)
            order = n//2 if n <= 27 else K
            polys = edges(expand(pairs, data), order)
            assert [sum(c*pow(X, i, PRIME) for i, c in enumerate(row)) % PRIME
                    for row in polys[:K+1]] == coeffs
            outputs.append(polys)
        else:
            outputs.append(coeffs)
    actual = next((j for j, (a, b) in enumerate(zip(*outputs)) if a != b), inf)
    assert actual == expected, (expected, actual, pairs, factors, changes)
    return expected


def chain(positions, first, rest):
    lows = positions[:1] + positions[1:-1:2]
    highs = positions[2::2] + positions[-1:]
    return list(zip(lows, highs, [first] + rest))


def examples(good, bad):
    rng = Random(61426)
    for t in range(1, 6):
        for gap in (1, 7):
            # Each consecutive pair of endpoints is separated by gap
            # free digits. Vary a subset in the last gap, then vary
            # several gaps simultaneously in the same word.
            positions = [i*(gap+1) for i in range(2*t)]
            pairs = chain(positions, rng.choice(bad),
                          [rng.choice(good) for _ in range(t-1)])
            factors = [None if j in positions else rng.choice(H)
                       for j in range(positions[-1]+1)]
            last = list(range(positions[-2]+1, positions[-1]))
            all_free = [j for j, f in enumerate(factors) if f]
            assert check(pairs, factors, last) == t+1
            # With just one pair this is the same cut, so sample a
            # different table for the second orientation comparison.
            if t == 1:
                l, q, first = pairs[0]
                pairs = [(l, q, bad[(bad.index(first)+1) % len(bad)])]
            assert check(pairs, factors, all_free) == 2
            for k in range(1, t):
                # Nonterminal cut at depth k plus all last-gap flips.
                j = positions[2*k-1]+1
                assert check(pairs, factors, [j]+last) == k+1
            yield t, gap, len(factors)


def random_cases(good, bad, spaced=False):
    rng = Random(999119)
    counts = Counter()
    max_digits = 0
    for t in range(1, 6):
        for gap in ((4, 7) if spaced else (0, 1, 7)):
            for _ in range(4):
                endpoints = []
                a = 1
                for i in range(2*t):
                    endpoints.append(a)
                    a += 1 + gap + rng.randrange(2)
                rng.shuffle(endpoints)
                max_digits = max(max_digits, a)
                pairs = [(*sorted(endpoints[i:i+2]), rng.choice(rng.choice([good, bad])))
                         for i in range(0, 2*t, 2)]
                factors = [None if j in endpoints else
                           rng.choice(H if spaced or rng.randrange(3) else ROWS)
                           for j in range(a)]
                factors[0] = rng.choice(H)
                changes = [j for j, f in enumerate(factors) if f in H and rng.randrange(2)]
                counts[check(pairs, factors, changes or [0])] += 1
    return counts, max_digits


def matchings(points):
    if not points:
        yield ()
        return
    for j in range(1, len(points)):
        for tail in matchings(points[1:j]+points[j+1:]):
            yield ((points[0], points[j]),)+tail


def rank_certificate():
    """Top four free positions. Minor in F_11[X]/(X^27-4), rows 0..15."""
    def mul(a, b):
        out = Counter()
        for i, v in a.items():
            for j, w in b.items():
                out[i+j] += v*w
        return out

    poly = {0: 1}
    for e in (2, 6, 18):
        poly = mul(poly, {-e: -1, 0: 3, e: -1})
    pos = {i: v for i, v in poly.items() if i > 0}
    neg = {i: v for i, v in poly.items() if i < 0}
    theta = pos | {i: -16*v for i, v in neg.items()}
    cols = []
    for f in ({0: 1}, pos, neg, mul(poly, theta)):
        for k in range(4):
            col = [0]*27
            for i, v in f.items():
                q, r = divmod(i+k, 27)
                col[r] = (col[r] + v*pow(4, q, 11)) % 11
            cols.append(col[:16])
    rows = [list(row) for row in zip(*cols)]
    det = 1
    steps = []
    for j in range(16):
        i = next(i for i in range(j, 16) if rows[i][j])
        rows[j], rows[i] = rows[i], rows[j]
        pivot = rows[j][j]
        steps.append((i, pivot))
        det = det*pivot*(-1 if i != j else 1) % 11
        for i in range(j+1, 16):
            scale = rows[i][j]*pow(pivot, -1, 11)
            rows[i] = [(u-scale*v) % 11 for u, v in zip(rows[i], rows[j])]
    assert det == 2
    print("Top-digit minor modulo 11:", det, "elimination steps:", steps)


def shortest_paths():
    # Color each pair by type and enumerate all interior gaps.
    # Check the cut argument separately by deleting all open pairs.
    checked = 0
    for t in range(1, 6):
        extremal = []
        for pairs in matchings(tuple(range(0, 4*t, 2))):
            for types in product((1, 2), repeat=t):
                checked += 1
                graph = [(l, r, u) for (l, r), u in zip(pairs, types)]
                def distance(j, edges):
                    return min((1 if u == 1 else 1+distance(l, edges)
                                for l, r, u in edges if l < j < r), default=inf)
                for j in range(1, 4*t-2, 2):
                    below = [e for e in graph if e[1] < j]
                    cut = min((1 if u == 1 else 1+distance(l, below)
                               for l, r, u in graph if l < j < r), default=inf)
                    assert cut == distance(j, graph)
                    if cut == t:
                        extremal.append((graph, j))
        target = chain(list(range(0, 4*t, 2)), 1, [2]*(t-1))
        assert extremal == [(target, 4*t-3)]
    print("Cut and extremal-chain checks for", checked, "typed matchings through t=5")


def main():
    rank_certificate()
    good, bad = tables()
    shortest_paths()
    print("Determinant nonzero at x=2 for all 228 admissible normalized tables")
    for t in good + bad:
        check([(0, 2, t)], [None, H[0], None], [1], exact=True)
    print("All 228 length-27 comparisons agree with the prediction, full integer polynomials")
    for i in range(3):
        pairs = chain([0, 1, 2, 4], bad[53*i], [good[7*i]])
        assert check(pairs, [None]*3+[H[0], None], [3], exact=True) == 3
    print("Three length-243 chains agree with integer edge counts through z^6")
    fixtures = list(examples(good, bad))
    print("Modular chains with t=1..5, gaps 1 and 7, first orders 2..6 in z")
    print("Largest chain length 3^" + str(max(a for t, g, a in fixtures)))
    counts, size = random_cases(good, bad)
    print("Random modular comparisons by first z order (inf means agreement through 6):",
          dict(counts))
    print("Largest random length 3^" + str(size))
    counts, size = random_cases(good, bad, spaced=True)
    print("Additional spaced modular comparisons with only free digits between marks:",
          dict(counts), "up to 3^" + str(size))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
