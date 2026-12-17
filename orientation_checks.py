"""Cross-table orientation tests. Python 3.10+, standard library.

Run 'python orientation_checks.py --full' for all 8,640 sampled comparisons
on two and three pairs and 180 targeted chain comparisons. There are
also 80 cases covering all masks under a reflected inner pair. The default
uses smaller samples. Both runs include complete, integer edge-polynomial
checks on short examples, deliberately outside the spacing hypothesis.

Positions are numbered from the least significant ternary digit. A pair
is (low, high, table) with the higher digit indexing rows. A flip bit on
both endpoints means one simultaneous normalized row and column reversal.
The graph prediction uses only these bits, the free flips and table types.

The modular tests compare polynomials truncated at z^6 at one correlation.
Distinct residues certify differences. Equal residues cannot certify an
identity or exclude a difference in a lower coefficient as a polynomial.
"""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import inf
from random import Random

from depth_checks import (BITS, H, K, MASK, PRIME, X, chain, edges, equal_rows,
                          evaluate, expand, matchings, multiply, signed, tables)


def reverse_table(table):
    return tuple(tuple(table[2][2]*v for v in row[::-1])
                 for row in table[::-1])


def predict(pairs, bits):
    """Return the first z order predicted by the interval conflicts."""
    @lru_cache(None)
    def depth(i):
        low, _, table = pairs[i]
        if not equal_rows(table):
            return 1
        return 1 + min((depth(j) for j, (l, r, _) in enumerate(pairs)
                        if l < low < r), default=inf)

    conflicts = []
    for i, (l, r, _) in enumerate(pairs):
        assert bits[l] == bits[r]
        if any(bits[j] != bits[l] for j in range(l+1, r)):
            conflicts.append(depth(i))
    return 1 + min(conflicts, default=inf)


def flip(pairs, factors, bits):
    new_pairs = [(l, r, reverse_table(t) if bits[l] else t)
                 for l, r, t in pairs]
    new_factors = [((1, -row[1], -1) if bits[i] and row else row)
                   for i, row in enumerate(factors)]
    return new_pairs, new_factors


def order(a, b):
    return next((i for i, (u, v) in enumerate(zip(a, b)) if u != v), inf)


def exact_checks(good, bad):
    """Compare every two words among all orientations of each example."""
    rng = Random(97531)
    cases = []
    for matching in matchings(tuple(range(4))):
        for pools in product((bad, good), repeat=2):
            pairs = [(l, r, rng.choice(pool))
                     for (l, r), pool in zip(matching, pools)]
            cases.append((pairs, [None]*4))
    cases.append((chain([0, 1, 2, 4], bad[0], [good[0]]),
                  [None, None, None, H[0], None]))
    counts = Counter()
    for pairs, factors in cases:
        n = 3**len(factors)
        owners = {j: i for i, (l, r, _) in enumerate(pairs) for j in (l, r)}
        for j, f in enumerate(factors):
            if f:
                owners[j] = len(set(owners.values()))
        responses = {}
        for settings in product((0, 1), repeat=len(set(owners.values()))):
            bits = tuple(settings[owners[j]] for j in range(len(factors)))
            oriented, singles = flip(pairs, factors, bits)
            response = edges(expand(oriented, singles), n//2)
            # Verify the separate transfer evaluation against the edge sum.
            assert [sum(c*pow(X, i, PRIME) for i, c in enumerate(row)) % PRIME
                    for row in response[:K+1]] == evaluate(oriented, singles)
            responses[bits] = response
        for a, b in combinations(responses, 2):
            bits = [u ^ v for u, v in zip(a, b)]
            actual = order(responses[a], responses[b])
            assert actual == predict(pairs, bits), (pairs, a, b, actual)
            counts[n, actual] += 1
    return counts


@lru_cache(maxsize=32768)
def transfer(data):
    """Cache common prefixes across all orientations in one sample."""
    if not data:
        return 1, 1, X, X
    digit = data[-1]
    if len(digit) == 2:
        low, table = digit
        matrices = [transfer(data[:low]+(row,)+data[low+1:-1])
                    for row in table]
    else:
        prefix = transfer(data[:-1])
        matrices = [signed(prefix, sign) for sign in digit]
    a, b, c = matrices
    return multiply(multiply(a, b), c)


def modular_response(pairs, factors):
    data = list(factors)
    for l, r, table in pairs:
        data[r] = (l, table)
    value = transfer(tuple(data))[0]
    return [(value >> (BITS*i)) & MASK for i in range(K+1)]


def modular_samples(good, bad, full):
    """All matchings and type assignments, with four free digits per gap.

    Compare a random starting word with each nontrivial table-change mask
    up to simultaneous reversal. Two pairs use every whole-gap mask. For
    three pairs use the two constant gap masks and three random draws with
    replacement, so the sample counts can include repeated comparisons.
    """
    rng = Random(231119)
    counts = Counter()
    two = [((0, 2), (1, 3)), ((0, 3), (1, 2)), ((0, 1), (2, 3))]
    for t, layouts in ((2, two), (3, matchings(tuple(range(6))))):
        repeats = (15 if t == 2 else 4) if full else 1
        for matching in layouts:
            sites = [(l*5, r*5) for l, r in matching]
            owners = {j: i for i, pair in enumerate(sites) for j in pair}
            size = max(owners)+1
            for pools in product((bad, good), repeat=t):
                for _ in range(repeats):
                    pairs = [(l, r, rng.choice(pool))
                             for (l, r), pool in zip(sites, pools)]
                    factors = [rng.choice(H) for _ in range(size)]
                    for j in owners:
                        factors[j] = None
                    base = modular_response(pairs, factors)
                    for mask in range(1, 1 << (t-1)):
                        flags = (range(8) if t == 2 else
                                 [0, 31]+[rng.randrange(32) for _ in range(3)])
                        for flag in flags:
                            bits = [(mask >> owners[j]) & 1 if j in owners
                                    else (flag >> (j//5)) & 1 for j in range(size)]
                            alt = modular_response(*flip(pairs, factors, bits))
                            actual = order(base, alt)
                            assert actual == predict(pairs, bits), (
                                pairs, factors, bits, actual)
                            counts[actual] += 1
                    transfer.cache_clear()
    assert sum(counts.values()) == (8640 if full else 1896)
    return counts


def targeted_chains(good, bad, full):
    """Reverse just table j, indexed from one, in an overlapping chain."""
    rng = Random(123)
    counts = Counter()
    for t in range(2, 7):
        for _ in range(12 if full else 2):
            positions = list(range(0, 10*t, 5))
            pairs = chain(positions, rng.choice(bad),
                          [rng.choice(good) for _ in range(t-1)])
            factors = [rng.choice(H) for _ in range(positions[-1]+1)]
            for j in positions:
                factors[j] = None
            base = evaluate(pairs, factors)
            for j in range(2, t+1):
                bits = [0]*len(factors)
                l, r, _ = pairs[j-1]
                bits[l] = bits[r] = 1
                alt = evaluate(*flip(pairs, factors, bits))
                actual = order(base, alt)
                assert actual == predict(pairs, bits) == j, (pairs, j, actual)
                counts[actual] += 1
    return counts


def inner_reflection(good, bad):
    """Nest a reversed pair in the last gap. Try every four-bit mask."""
    rng = Random(7713)
    counts = Counter()
    for b in range(1, 6):
        marks = list(range(0, 10*(b+1), 5))
        l, r = marks[-3:-1]
        pairs = chain(marks[:-3]+marks[-1:], rng.choice(bad),
                      [rng.choice(good) for _ in range(b-1)])
        pairs.append((l, r, rng.choice(good)))
        factors = [rng.choice(H) for _ in range(marks[-1]+1)]
        for j in marks:
            factors[j] = None
        base = modular_response(pairs, factors)
        for mask in range(16):
            bits = [0]*len(factors)
            bits[l] = bits[r] = 1
            for j in range(4):
                bits[l+1+j] = (mask >> j) & 1
            alt = modular_response(*flip(pairs, factors, bits))
            actual = order(base, alt)
            assert actual == predict(pairs, bits) == b+1, (b, mask, actual)
            counts[actual] += 1
        transfer.cache_clear()
    return counts


def reflection_minor():
    """Rows 0..15 of the second certificate in the reflected-pair proof."""
    # In F_11 use phi = 4 and X^27 = 4. Split before reducing exponents.
    eta = {}
    for terms in product((-1, 0, 1), repeat=3):
        degree = sum(a*b for a, b in zip(terms, (2, 6, 18)))
        if degree:
            coeff = (-1)**(3-terms.count(0))*3**terms.count(0)
            eta[degree] = coeff*(pow(4, -2, 11) if degree > 0 else -16)
    rows = [[0]*16 for _ in range(16)]
    for i in range(8):
        rows[i][i] = 1
        for j, coeff in eta.items():
            q, r = divmod(i+j, 27)
            if r < 16:
                rows[r][8+i] = (rows[r][8+i]+coeff*pow(4, q, 11)) % 11
    pivots = []
    det = 1
    for j in range(16):
        pivot = rows[j][j]
        pivots.append(pivot)
        det = det*pivot % 11
        for i in range(j+1, 16):
            scale = rows[i][j]*pow(pivot, -1, 11)
            rows[i] = [(a-scale*b) % 11 for a, b in zip(rows[i], rows[j])]
    assert pivots == [1]*8+[5, 10, 3, 2, 1, 10, 5, 5], pivots
    assert det == 2
    print("Reflected-pair minor modulo 11:", det)


def component_checks():
    """One free vertex per gap suffices to test which levels occur."""
    checked = 0
    for t in range(1, 6):
        last = []
        for layout in matchings(tuple(range(2*t))):
            owner = {j: i for i, pair in enumerate(layout) for j in pair}
            edges = []
            for l, r in layout:
                ends = {owner[j] for j in range(l+1, r)}
                gaps = set(range(t+l, t+r))
                edges.append(ends | gaps)
            for types in product((1, 2), repeat=t):
                checked += 1
                # Breadth-first propagation from type I pairs.
                active = {i for i, a in enumerate(types) if a == 1}
                labels = list(range(3*t-1))
                old = len(labels)
                old_pairs = t
                for b in range(1, t+1):
                    previous = active.copy()
                    if b > 1:
                        active.update(i for i, (l, _) in enumerate(layout)
                                      if any(layout[p][0] < l < layout[p][1]
                                             for p in previous))
                    hits = set()
                    for p in active:
                        for j in edges[p]:
                            if j >= t and labels[j] == j:
                                hits.add(j)
                            if labels[p] != labels[j]:
                                lo, hi = sorted((labels[p], labels[j]))
                                labels = [lo if v == hi else v for v in labels]
                    count = len(set(labels))
                    pair_count = len(set(labels[:t]))
                    assert old-count == len(hits)+old_pairs-pair_count
                    assert (old > count) == bool(hits)
                    if b == t and old > count:
                        last.append((list(layout), types, hits))
                    old, old_pairs = count, pair_count
        target = chain(list(range(2*t)), 1, [2]*(t-1))
        assert last == [([(l, r) for l, r, _ in target],
                         (1,)+(2,)*(t-1), {3*t-2})]
    assert checked == 32054
    print("Component drops and attainable orders:", checked, "typed matchings")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true",
                        help="run the larger modular samples")
    args = parser.parse_args()
    reflection_minor()
    component_checks()
    good, bad = tables()
    print("Full integer edge polynomials by (length, order):",
          dict(exact_checks(good, bad)), flush=True)
    print(f"Modular tests at x={X} modulo {PRIME}, inf means a tie through z^{K}")
    print("All four-bit inner masks:", dict(inner_reflection(good, bad)), flush=True)
    for title, check in (("Cross-table samples", modular_samples),
                         ("Overlap chains", targeted_chains)):
        counts = check(good, bad, args.full)
        print(title, sum(counts.values()), dict(sorted(counts.items())), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
