"""Integer checks for aligned rows and reciprocal three-row arrays.

Run python stack_examples.py with Python 3.10+ and assertions enabled.
Gap bits are in increasing digit order, with 0 denoting (1,1,-1).
Inputs use slot matrices. The output check enumerates signed subsets
of edges by their number of runs, independently of the row formulas.
All x coefficients are retained through the first difference, or
through the full polynomial degree when an exact tie is reported.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, inf

from chain_checks import edges


H = ((1, 1, -1), (1, -1, -1))
FLAT = (1, 1, 1)


def tensor(outer, inner):
    return tuple(a*b for a in outer for b in inner)


def stack(rows, bits):
    gap = (1,)
    for b in bits:
        gap = tensor(H[b], gap)
    return tuple(a for row in rows for a in tensor(gap, row))


def fg(row, limit, width):
    """Prepend one slot at a time to the first column (F, xyG)."""
    f = [1] + [0]*limit
    g = [0]*(limit+1)
    for s in reversed(row):
        for j in range(limit, -1, -1):
            g[j] = s*f[j] + (g[j] << width)
            if j:
                f[j] += s*(g[j-1] << width)
    return f, g


def gram(rows, limit, width):
    """Return the F list and all x^(n-1) G_i^* G_j, by z degree."""
    fs, gs = zip(*(fg(r, limit, width) for r in rows))
    stars = [fg(r[::-1], limit, width)[1] for r in rows]
    # Raw reversal implements x^(n-1) G^* on each coefficient.
    return fs, [{(i, j): sum(a[l]*b[k-l] for l in range(k+1))
                 for i, a in enumerate(stars) for j, b in enumerate(gs)}
                for k in range(limit+1)]


def coprime(rows):
    """A nonzero resultant at x=2 modulo 101 proves coprimality in Q(x)[Y]."""
    def value(row):
        return sum(s << i for i, s in enumerate(row)) % 101
    a = [value(row) for row in rows]
    b = [value(row[::-1]) for row in reversed(rows)]
    if not a[-1] or not b[-1]:
        return False
    while b:
        while len(a) >= len(b):
            c = a[-1]*pow(b[-1], -1, 101)
            shift = len(a)-len(b)
            for i, t in enumerate(b):
                a[i+shift] = (a[i+shift]-c*t) % 101
            while a and not a[-1]:
                a.pop()
        a, b = b, a
    return len(a) == 1


def lags(g):
    return g[0, 2], g[0, 1]+g[1, 2], g[0, 0]+g[1, 1]+g[2, 2]


def inspect(u, v, limit):
    m, n = len(u), len(u[0])
    assert m == len(v) and m % 2 and n % 2
    assert all(len(r) == n and set(r) <= {-1, 1} for r in u+v)
    # Each F coefficient at j has at most C(n,2j) contributions.
    # The sum of absolute coefficients in a Gram entry at j is at
    # most C(2n,2j+2), by choosing odd subsets of the two copies.
    # The base also accommodates subtraction and summing up to m rows.
    bound = max(max(comb(n, 2*j), comb(2*n, 2*j+2)) for j in range(limit+1))
    width = (4*m*bound).bit_length()
    f, a = gram(u, limit, width)
    _, b = gram(v, limit, width)
    assert a[0] == b[0], "Row symbols are not aligned"
    k = next((j for j in range(limit+1) if a[j] != b[j]), inf)
    q = next((j for j in range(limit+1) if any(t[j] != f[0][j] for t in f)), inf)
    if k == inf:
        assert limit >= n-1 or u == v
    if q == inf:
        assert limit >= n//2
    reciprocal = m == 3 and a[0][0, 1] == a[0][1, 2] and q == 1
    if not reciprocal:
        assert q > 1 or coprime(u)
    return reciprocal, k, q, a, b


@lru_cache(maxsize=32)
def response(rows, bits, limit):
    word = stack(rows, bits)
    # Each edge subset with j runs has 2j endpoints. Packed integers
    # compare polynomials exactly since each digit difference has
    # magnitude strictly below half the base.
    width = (4*max(comb(len(word), 2*j) for j in range(limit+1))).bit_length()
    return edges(word, limit, width)


def check(u, v, pairs, limit, expected):
    reciprocal, d, q, a, b = inspect(u, v, limit)
    assert (reciprocal, d, q) == expected, (reciprocal, d, q, expected)
    counts = Counter()
    for left, right in pairs:
        assert len(left) == len(right) >= 2
        k = min(d, q) if left != right else d
        if reciprocal:
            assert any(i == j for i, j in zip(left, right))
            delayed = k < inf and lags(a[k]) == lags(b[k])
            predicted = k + 1 + int(delayed)
        else:
            predicted = k + 1
        length = len(u)*len(u[0])*3**len(left)
        cutoff = length//2 if predicted == inf else predicted
        p = response(u, left, cutoff)
        r = response(v, right, cutoff)
        actual = next((j for j in range(cutoff+1) if p[j] != r[j]), inf)
        assert actual == predicted, (expected, left, right, predicted, actual)
        counts[actual] += 1
    return counts


def gaps(g, proper=False):
    # The reciprocal theorem excludes switching every digit at once.
    for a, b in product(product((0, 1), repeat=g), repeat=2):
        if not proper or any(i == j for i, j in zip(a, b)):
            yield a, b


def outer(rows, bit):
    return tuple(tensor(H[bit], r) for r in rows)


def inner(rows, p):
    return tuple(tensor(r, p) for r in rows)


def reciprocal_cases():
    counts = Counter()
    # All reciprocal sign tables with different row autocorrelations,
    # up to common sign. Reverse a common lower triple in every row.
    tables = 0
    for b, c, s, t in product((1, -1), repeat=4):
        x, y = (1, b, c), (s, t, s)
        if x == y or x == tuple(-v for v in y):
            continue
        rows = (x, y, x[::-1])
        u, v = outer(rows, 0), outer(rows, 1)
        assert all(r != w and r != tuple(-a for a in w) for r, w in zip(u, v))
        result = check(u, v, gaps(2, True), 1, (True, 1, 1))
        assert result == {3: 12}
        counts.update(result)
        tables += 1
    assert tables == 12

    rows = (H[0], FLAT, H[0][::-1])
    u, v = outer(rows, 0), outer(rows, 1)
    counts.update(check(u, v, gaps(3, True), 1, (True, 1, 1)))
    # A common innermost flip changes the rows but preserves their
    # entire Gram matrix. Check the full output in the unchanged gap.
    u, v = inner(rows, H[0]), inner(rows, H[1])
    counts.update(check(u, v, gaps(2, True), 8, (True, inf, 1)))
    # A pair with an actual F difference at degree two in the common
    # innermost words. Here the sum over lags is already visible.
    raw = (H[0], FLAT, H[1])
    p, r = (stack(raw, (bit,)) for bit in (0, 1))
    result = check(inner(rows, p), inner(rows, r), gaps(2, True),
                   1, (True, 1, 1))
    assert result == {2: 12}
    counts.update(result)
    # Nest a sixth-order example as the new common inner word.
    # Independently compute k=2 on the resulting length-243 rows.
    p, r = (stack(rows, (0, bit)) for bit in (0, 1))
    same = ((0, 1), (0, 1))
    partial = ((0, 1), (1, 1))
    result = check(inner(rows, p), inner(rows, r), (same, partial),
                   2, (True, 2, 1))
    assert result == {3: 2}
    counts.update(result)
    print("Reciprocal triples, output length up to 6561:", dict(counts))
    return sum(counts.values())


def ordinary_cases():
    counts = Counter()
    raw = (H[0], FLAT, H[1])
    more = raw + (FLAT, FLAT)
    for rows in (raw, more):
        u, v = outer(rows, 0), outer(rows, 1)
        counts.update(check(u, v, gaps(2), 1, (False, 1, 1)))
    # The lower rows already differ at degree two. The two aligned
    # lists also have a first Gram difference at degree two.
    p, r = (stack(raw, (bit,)) for bit in (0, 1))
    rows = (p, r, p[::-1])
    u, v = outer(rows, 0), outer(rows, 1)
    counts.update(check(u, v, gaps(2), 2, (False, 2, 2)))
    # Repetition introduces a common self-reciprocal factor in Y.
    # This case needs the common-autocorrelation alternative.
    pairs = (((0, 1), (1, 0)), ((1, 1), (1, 1)))
    counts.update(check(u*3, v*3, pairs, 2, (False, 2, 2)))
    print("Ordinary arrays, output length up to 6561:", dict(counts))
    return sum(counts.values())


def all_small():
    """Exhaust all 3 by 3 arrays up to common sign with two gap digits.

    Group the actual length-81 outputs by their entire autocorrelation.
    Use reversal to align a partner, then test every unordered pair.
    A common base, valid through full order, lets packed entries serve
    directly as dictionary keys.
    """
    from collections import defaultdict
    from itertools import combinations

    groups = defaultdict(list)
    for tail in product((1, -1), repeat=8):
        s = (1,)+tail
        rows = (s[:3], s[3:6], s[6:])
        for gap in product(range(2), repeat=2):
            f = response(rows, gap, 40)
            groups[f[1]].append((rows, gap, f))

    counts = Counter()
    assert sum(map(len, groups.values())) == 1024
    for group in groups.values():
        size = len(group)
        assert size & (size-1) == 0
        deficit = 4-(size.bit_length()-1)
        for (u, a, f), (v, b, h) in combinations(group, 2):
            for _ in range(2):
                if gram(u, 0, 12)[1] == gram(v, 0, 12)[1]:
                    reciprocal, d, q, left, right = inspect(u, v, 2)
                    if not reciprocal or any(i == j for i, j in zip(a, b)):
                        break
                v = tuple(t[::-1] for t in v[::-1])
                b = tuple(1-i for i in b)
            else:
                raise AssertionError("No aligned orientation")
            k = min(d, q) if a != b else d
            pred = k+1
            if reciprocal and k < inf and lags(left[k]) == lags(right[k]):
                pred += 1
            actual = next((i for i in range(41) if f[i] != h[i]), inf)
            assert actual == pred and (actual == inf or actual <= 1+deficit)
            counts[actual] += 1
    assert len(groups) == 135 and counts == {inf: 1024, 2: 2448, 3: 48}
    print("All length-81 two-digit stacks:", len(groups), "classes,", dict(counts))
    return sum(counts.values())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print("Exact stack comparisons by separation index (inf = full equality)")
    print("Total:", reciprocal_cases() + ordinary_cases() + all_small())
