"""Odd row lists and common ternary gaps. Python 3.10+, standard library.

Run python odd_gap_checks.py with assertions enabled. Digits in the gap
are applied from the inside out. Every check compares all pairs of gap
orientations, keeping the signed input rows fixed.

The integer tests enumerate signed edge subsets by a recurrence, with
all x coefficients packed exactly. The other tests use transfer matrices
at one finite-field correlation. Distinct residues certify a difference.
Equal residues alone do not prove equality of polynomial coefficients.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb, inf
from random import Random

from chain_checks import FIRST, NEXT, edges as packed_edges, word
from depth_checks import BITS, H, K, MASK, PRIME, X, edges, multiply, signed


def determinant(matrix):
    """Cofactor expansion, at most 6 by 6 in the certificates."""
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j * v * determinant([r[:j]+r[j+1:] for r in matrix[1:]])
               for j, v in enumerate(matrix[0]) if v)


def certificates():
    # Coefficients of p after clearing P(X) P(X^3) for both gap flips.
    for sigma, target in ((1, 26624), (-1, 80512)):
        p = Counter({-1: 3, 5: -1, -7: -1})
        for i, a in ((-3, 3), (-1, -1), (1, 1)):
            for j, b in ((-2, -1), (0, 3), (2, -1)):
                p[i+j] += sigma*a*b
        cols = []
        for sign, start in ((1, -1), (-1, -2)):
            for shift in range(start, start+3):
                col = [0]*9
                for i, a in p.items():
                    col[(sign*i+shift) % 9] += sign*a
                cols.append(col[:6])
        assert determinant(list(zip(*cols))) == target
    # Homogeneous quartic. Five values at b=1 certify the polynomial.
    for a in range(5):
        b = 1
        rows = [[a, 3*b, -3*a, -b], [-b, a, 3*b, -3*a],
                [-3*a, -b, a, 3*b], [3*b, -3*a, -b, a]]
        assert determinant(rows) == 64*(a**4-b**4)
    print("Exact 6 by 6 minors and quartic determinant passed")


def tensor(outer, inner):
    return tuple(a*b for a in outer for b in inner)


def fifteen():
    # Two nontrivial autocorrelation partners outside the ternary lengths.
    return [tuple(1 if c == "+" else -1 for c in s)
            for s in ("+++++--++--+-+-", "+++---+---+--+-")]


def family(k, digits):
    """Chain of k-1 tables with 'digits' free positions in its last gap."""
    size = 2*k-2+digits
    places = tuple(range(2*k-3))+(size-1,)
    tables = [FIRST]+[NEXT]*(k-2)
    return [tuple(word((1,)*(2*k-3)+turns+(1,), places, tables))
            for turns in product((1, -1), repeat=digits)]


def order(a, b):
    return next((i for i, (u, v) in enumerate(zip(a, b)) if u != v), inf)


def all_pairs(outputs, expected):
    for (u, a), (v, b) in combinations(outputs.items(), 2):
        assert order(a, b) == expected, (u, v, expected, order(a, b))
    return comb(len(outputs), 2)


def rank_mod(rows):
    """A nonzero minor modulo PRIME witnesses a rank lower bound."""
    pivots = {}
    for row in rows:
        row = [a % PRIME for a in row]
        for i in range(len(row)):
            if not row[i]:
                continue
            if i not in pivots:
                scale = pow(row[i], -1, PRIME)
                pivots[i] = [a*scale % PRIME for a in row]
                break
            row = [(a-row[i]*b) % PRIME for a, b in zip(row, pivots[i])]
    return len(pivots)


def exact_inputs(rows, k):
    """Use unpacked edge sums to test the hypotheses independently."""
    n = len(rows[0])
    assert n % 2 and all(len(r) == n for r in rows)
    polys = [edges(row, n//2 if k == inf else k) for row in rows]
    assert min(order(polys[0], p) for p in polys[1:]) == k
    if k == inf:
        return 0
    assert k >= 2
    differences = [[a-b for a, b in zip(p[k], polys[0][k])] for p in polys[1:]]
    return rank_mod(differences)


def exact_case(rows, k, gaps):
    """Check all z levels in a tie, through the first difference otherwise."""
    m, n = len(rows), len(rows[0])
    assert m % 2
    rank = exact_inputs(rows, k)
    if k < inf:
        assert rank >= 1
    for g in gaps:
        length = m*n*3**g
        cutoff = length//2 if k == inf else k+1
        # A union of j runs of edges is determined by 2j endpoints.
        # The base exceeds four times every coefficient bound, even at
        # full order, so equality of packed integers tests all x powers.
        width = (4*max(comb(length, 2*j) for j in range(cutoff+1))).bit_length()
        outputs = {}
        for bits in product(range(2), repeat=g):
            gap = (1,)
            for bit in bits:
                gap = tensor(H[bit], gap)
            out = tuple(x for row in rows for x in tensor(gap, row))
            assert len(out) == length
            outputs[bits] = packed_edges(out, cutoff, width)
        count = all_pairs(outputs, k+1)
        print(f"n={n}, m={m}, g={g}, output length {length}, "
              f"through z^{cutoff}, {count} comparisons, order {k+1}")
    return rank


def three_row_example():
    """The 3^7 example outside the disjoint matching family in Section 5."""
    pool = family(2, 2)[:3]
    diffs = [edges(row, 2)[2] for row in pool]
    assert [[r[j]-diffs[0][j] for j in (5, 11)] for r in diffs[1:]] == [
        [0, -24], [-8, 8]]
    outputs = {}
    quartet = {}
    reference = None
    for turn_j, turn_array, e, f in product(range(2), repeat=4):
        s = []
        choices = ((0, 0), (0, 1), (1, 0))
        for slot in range(3**7):
            i, j, k, l, p, q, r = ((slot // 3**t) % 3 for t in range(7))
            if turn_j:
                i, l = 2-i, 2-l
            if turn_array:
                j, k, r = 2-j, 2-k, 2-r
            v, w = choices[r]
            s.append(FIRST[l][i]*H[v][j]*H[w][k]*H[e][p]*H[f][q])
        normalized = tuple(t*s[0] for t in s)
        if not turn_j and not turn_array:
            assert normalized == tuple(t for row in pool
                                       for t in tensor(H[f], tensor(H[e], row)))
            width = (4*comb(len(s), 6)).bit_length()
            quartet[e, f] = packed_edges(s, 3, width)
        # Evaluate the symbol times its reversal in a base larger than
        # twice the maximum coefficient size, so distinct norms cannot tie.
        width = (2*len(s)+1).bit_length()
        def pack(row):
            return sum(v << (width*i) for i, v in enumerate(row))
        norm = pack(s)*pack(reversed(s))
        if reference is None:
            reference = norm
        assert norm == reference
        assert normalized not in outputs
        outputs[normalized] = turn_j, turn_array
    assert len(outputs) == 16
    assert all_pairs(quartet, 3) == 6
    print("Length 2187: 16 distinct orientations, 4 words separating at z^3")


def integer_tests():
    print("Exact integer edge polynomials")
    a, b, c, _ = [tensor(p, q) for p, q in product(H, repeat=2)]
    exact_case([a, b, tuple(-x for x in c)], inf, (1, 2))
    a, b = fifteen()
    exact_case([a, b, tuple(-x for x in a), b[::-1], a], 2, (1, 2))
    rows = family(2, 2)
    assert exact_case(rows+[rows[1][::-1]], 2, (2,)) >= 2
    a, b = family(3, 1)
    exact_case([a, tuple(-x for x in b), a[::-1]], 3, (1, 2))
    # For k=3 the larger four-row pool is used in modular output tests.
    # Two independent leading differences rule out rational proportionality.
    for k in (2, 3):
        rank = exact_inputs(family(k, 2), k)
        assert rank >= 2
        print(f"Input polynomials at z^{k}, length {3**(2*k)}, rank >= {rank}")


@lru_cache(None)
def matrix(row):
    """Multiply the slot matrices, caching repeated thirds in long rows."""
    if len(row) == 1:
        return signed((1, 1, X, X), row[0])
    if len(row) % 3:
        cut = len(row)//2
        return multiply(matrix(row[:cut]), matrix(row[cut:]))
    cut = len(row)//3
    return multiply(multiply(matrix(row[:cut]), matrix(row[cut:2*cut])),
                    matrix(row[2*cut:]))


def coefficients(mat):
    return tuple((mat[0] >> (BITS*i)) & MASK for i in range(K+1))


def lift(mat, bits):
    for bit in bits:
        a, b, c = (signed(mat, v) for v in H[bit])
        mat = multiply(multiply(a, b), c)
    return mat


def rigidity(symbols, labels):
    """Positive Y lags of A*B+A B* on anti-invariant row weights.

    The symbols are (S(1/X), S(X)), up to common nonzero scalings.
    Labels i and -i denote opposite signs of the same normalized row.
    """
    columns = {j: i for i, j in enumerate(sorted(set(map(abs, labels))))}
    equations = []
    for lag in range(1, len(labels)):
        row = [0]*len(columns)
        for u, v in zip(labels, labels[lag:]):
            weight = symbols[u][0]*symbols[v][1]
            row[columns[abs(u)]] -= weight
            row[columns[abs(v)]] += weight
        equations.append(row)
    return len(columns)-rank_mod(equations)


def modular_cases(pool, k, lists, gaps):
    """Run every mask on each list, including all choices of starting gap."""
    assert all(row[0] == 1 for row in pool) and len(set(pool)) == len(pool)
    mats = {s*j: signed(matrix(row), s)
            for j, row in enumerate(pool, 1) for s in (1, -1)}
    symbols = {j: (b & MASK, c & MASK) for j, (_, b, c, _) in mats.items()}
    for i, j in combinations(range(1, len(pool)+1), 2):
        assert order(coefficients(mats[i]), coefficients(mats[j])) == k
    blocks = {bits: {j: lift(mat, bits) for j, mat in mats.items()}
              for g in gaps for bits in product(range(2), repeat=g)}
    counts = Counter()
    for labels in lists:
        assert len(labels) % 2 and rigidity(symbols, labels) == 1, labels
        expected = inf if len(set(map(abs, labels))) == 1 else k+1
        for g in gaps:
            outputs = {}
            for bits in product(range(2), repeat=g):
                blocks_g = blocks[bits]
                result = blocks_g[labels[0]]
                for j in labels[1:]:
                    result = multiply(result, blocks_g[j])
                outputs[bits] = coefficients(result)
            counts[g, expected] += all_pairs(outputs, expected)
    matrix.cache_clear()
    return counts


def modular_tests():
    print(f"Modular checks at x={X} modulo {PRIME}, inf means a tie through z^{K}")
    # Exhaust all lists from two rows and their negatives up to global sign.
    lists = ((head,)+tail for m in (3, 5, 7) for head in (1, 2)
             for tail in product((1, -1, 2, -2), repeat=m-1))
    counts = modular_cases(fifteen(), 2, lists, (1, 2))
    assert sum(counts.values()) == 7*(32+512+8192)
    print("Exhaustive signed lists, length-15 rows, by (g, order)", dict(counts))

    rng = Random(320217)
    counts = Counter()
    for k in range(2, 6):
        # Every list includes all four rows, in independently chosen signs.
        samples = []
        for m in (5, 7, 9, 11, 17):
            for _ in range(8):
                labels = [1, 2, 3, 4]+[rng.randint(1, 4) for _ in range(m-4)]
                rng.shuffle(labels)
                samples.append(tuple(j*rng.choice((1, -1)) for j in labels))
        counts.update(modular_cases(family(k, 2), k, samples, (2, 3)))
    assert sum(counts.values()) == 4*5*8*(6+28)
    print("Four-row samples by (g, order)", dict(sorted(counts.items())))

    # Even m can leave a nonconstant kernel. These four rows in order
    # are invariant as an array under simultaneous reversal of both axes.
    cube = [tensor(p, q) for p, q in product(H, repeat=2)]
    symbols = {i: (matrix(row)[1] & MASK, matrix(row)[2] & MASK)
               for i, row in enumerate(cube, 1)}
    assert rigidity(symbols, (1, 2, 3, 4)) == 2
    print("Odd lists have nullity one. The even four-row test has nullity two.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    certificates()
    three_row_example()
    integer_tests()
    modular_tests()
