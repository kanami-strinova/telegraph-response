"""Two successive gap pullbacks, checked against expanded binary words.

Python 3.10+, standard library. Use --full for all 704 exact length-243
polynomial checks (slower). Integer residues separate unequal responses;
a match of residues alone does not certify equality.
"""
import argparse
from collections import Counter, defaultdict
from itertools import product


def collect(terms):
    out = Counter()
    for key, value in terms:
        out[key] += value
    return tuple(sorted((k, v) for k, v in out.items() if v))


def entries(row):
    # After the lower gap, remove a common scale and diagonal conjugation.
    # The four signed h blocks give matrices (1,v; RW/v,R), v = s*q^e.
    # Here q is the ratio of the upper right entries for h_- and h_+.
    # It is nonconstant already at leading order in y. Enumerate paths
    # through three blocks, recording exponents of R, W and q.
    terms = [[] for _ in range(4)]
    for path in product(range(2), repeat=4):
        r = w = m = 0
        coeff = 1
        for (s, e), i, j in zip(row, path, path[1:]):
            r += i
            w += i > j
            m += e*(j-i)
            if i != j:
                coeff *= s
        terms[2*path[0]+path[3]].append(((r, w, m), coeff))
    return tuple(map(collect, terms))


def families():
    # Keep exactly the arrays whose rows have common lower diagonal data.
    # Inside each such family the upper triple tests B0*C1+B1*C2 and
    # B0*C2. Expand these in the lower gap variables, with no gap lengths.
    rows = defaultdict(list)
    off = {}
    for row in product(tuple(product((1, -1), (0, 1))), repeat=3):
        a, b, c, d = entries(row)
        rows[a, d].append(row)
        off[row] = b, c
    groups = defaultdict(list)
    for diag, choices in rows.items():
        for array in product(choices, repeat=3):
            if array[0][0][0] < 0:
                continue
            b, c = zip(*(off[row] for row in array))
            tests = collect(((j-i, p+r, q+s, m+n), u*v)
                            for i, j in ((0, 1), (1, 2), (0, 2))
                            for (p, q, m), u in b[i]
                            for (r, s, n), v in c[j])
            groups[diag, tests].append(array)
    assert len(rows) == 15 and len(off) == 64
    assert Counter(map(len, groups.values())) == {2: 268, 4: 40, 8: 1}
    return rows, list(groups.values())


def gap(word, signs):
    for middle in signs:
        word = tuple(a*s for a in (1, middle, -1) for s in word)
    return word


def expand(row, lower):
    return tuple(t for s, e in row for t in gap((s, s*(1-2*e), -s), lower))


def packed(word):
    # Independent edge-subset expansion. An occupied edge contributes
    # x*s_i*s_{i+1}, a new run also contributes z. At x=2^(n+1), z=x^n
    # all bidegrees occupy distinct positions. Coefficient differences
    # are at most 2^n by the number of subsets, so equality is exact.
    n = len(word)
    a, b = 1, 0
    for s, t in zip(word, word[1:]):
        a, b = a+b, ((a << (n*(n+1)))+b) << (n+1)
        if s != t:
            b = -b
    return a+b


def specialized(groups, lower, upper):
    # Multiply the individual slots at x=2, z=3, rescaled to (1,s;6s,2).
    # Cache only identical expanded row blocks. No gap formula is used.
    modulus = 2**61-1
    matrices = {}
    for row in {r for group in groups for array in group for r in array}:
        a, b, c, d = 1, 0, 0, 1
        for s in gap(expand(row, lower), upper):
            a, b = (a+6*s*b) % modulus, (s*a+2*b) % modulus
            c, d = (c+6*s*d) % modulus, (s*c+2*d) % modulus
        matrices[row] = a, b, c, d
    seen = set()
    for group in groups:
        values = set()
        for array in group:
            a, b = 1, 0
            for row in array:
                u, v, w, t = matrices[row]
                a, b = a*u+b*w, a*v+b*t
            values.add(a % modulus)
        value, = values
        assert value not in seen
        seen.add(value)
    print("Gap lengths", (len(lower), len(upper)), "distinct residues", len(seen))


def check(full):
    rows, groups = families()
    keys = set()
    for choices in rows.values():
        key, = {packed(expand(row, (1,))) for row in choices}
        keys.add(key)
    assert len(keys) == len(rows)
    print("64 rows, 15 exact responses at length 27")
    specialized(groups, (1,), (1,))
    specialized(groups, (1,)*4, (1,)*2)
    specialized(groups, (-1, 1, -1, 1, -1), (1, -1, 1))
    # At length 243 the first specialization already separates groups.
    # Check ties directly in one group of each size, or in every group.
    counts = Counter()
    for group in groups:
        if full or not counts[len(group)]:
            values = {packed(tuple(t for row in array
                                   for t in gap(expand(row, (1,)), (1,))))
                      for array in group}
            assert len(values) == 1
            counts[len(group)] += 1
    print("Length 243 exact tie checks by group size", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    check(parser.parse_args().full)
