"""Finite checks for two exceptional ternary digits. Python 3.10+, stdlib.

The higher digit selects the row and the lower digit the column. Positions
start at zero, with digit 0 least significant. All signs are normalized by
fixing the first entry to +1. The tests exhaust the stated digit templates,
not the full set of words of lengths 27 and 81.
"""
from collections import Counter, defaultdict
from itertools import product
from math import prod


H = (1, 1, -1)


def reverse(s):
    # On a row-major matrix, reverse both axes and restore the first sign.
    return tuple(s[-1]*a for a in reversed(s))


def ac2(s):
    """Two-dimensional aperiodic autocorrelation, up to simultaneous negation of lags."""
    return tuple(sum(s[3*i+j]*s[3*(i+h)+j+k]
                     for i in range(3-h) for j in range(3) if 0 <= j+k < 3)
                 for h in range(3) for k in range(-2, 3))


def rank_one(s):
    return all(s[3*i+j] == s[3*i]*s[j] for i, j in product(range(3), repeat=2))


def equal_rows(s):
    # The two positive lags of (a,b,c) are ab+bc and ac.
    return len({(a*b+b*c, a*c) for a, b, c in (s[:3], s[3:6], s[6:])}) == 1


def matrices():
    groups = defaultdict(list)
    for tail in product((1, -1), repeat=8):
        s = (1,)+tail
        groups[ac2(s)].append(s)
    pairs = []
    for group in groups.values():
        if any(not rank_one(s) and s != reverse(s) for s in group):
            a, b = group
            assert b == reverse(a) and equal_rows(a) == equal_rows(b)
            pairs.append((a, b))
    good = sum(equal_rows(a) for a, _ in pairs)
    assert len(groups) == 135 and len(pairs) == 114 and good == 12
    print("3 x 3 arrays:", len(groups), "classes,", len(pairs), "eligible,", good,
          "with equal row autocorrelations")
    return pairs


def ac_key(s):
    # S(B) S_rev(B) stores all lags. Any coefficient difference has
    # magnitude <= 2*n < B, so equality at B implies equality at every lag.
    assert 2*len(s) < 256
    a = b = 0
    for x, y in zip(s, reversed(s)):
        a, b = (a << 8)+x, (b << 8)+y
    return a*b


def sample(s):
    # Slot recursion at (r,z)=(2,3). An inequality certifies a difference.
    f, g = 1, 0
    for x in reversed(s):
        f, g = f+6*x*g, x*f+2*g
    return f


def packed(s):
    # Use a different recursion over subsets of edges. A selected edge
    # contributes r times its sign, with an additional z at a run start.
    # Set B=2^(n+1), r=B, z=B^n. The exponent p+n*j encodes (p,j)
    # injectively since p<n. A difference has coefficients bounded by 2^n
    # from the 2^(n-1) subsets per word. Reduction modulo B is exact.
    n = len(s)
    width = n+1
    a, b = 1, 0
    for x, y in zip(s, s[1:]):
        a, b = a+b, ((a << (n*width))+b) << width
        if x != y:
            b = -b
    return a+b


def check_ac(words, seen):
    assert len(set(words)) == len(words)
    key, = {ac_key(s) for s in words}
    assert key not in seen
    seen.add(key)


def separated(pairs, gap):
    middles = [tuple(prod(h[i] for h, i in zip(hs, digits))
                     for digits in product(range(3), repeat=gap))
               for hs in product((H, reverse(H)), repeat=gap)]
    seen = set()
    counts = Counter()
    for pair in pairs:
        words = [tuple(s[3*i+j]*x for i in range(3) for x in mid for j in range(3))
                 for s, mid in product(pair, middles)]
        check_ac(words, seen)
        distinct = len({packed(s) for s in words})
        assert distinct == (1 if equal_rows(pair[0]) else 2**gap)
        counts[distinct] += 1
    print("Gap", gap, "distinct responses per group (frequency):", dict(counts))


def crossed(pairs):
    # Matrix R uses digits (0,2), matrix S uses (1,3). Their two
    # normalized reversals can be selected independently.
    indices = [(3*b+d, 3*a+c) for a, b, c, d in product(range(3), repeat=4)]
    seen = set()
    hits = 0
    for left, right in product(pairs, repeat=2):
        words = [tuple(r[i]*s[j] for i, j in indices)
                 for r, s in product(left, right)]
        check_ac(words, seen)
        same = len({sample(s) for s in words}) == 1
        if same:
            same = len({packed(s) for s in words}) == 1
        assert same == (equal_rows(left[0]) and equal_rows(right[0]))
        hits += same
    assert len(seen) == 114**2 and hits == 12**2
    print("Crossed digits:", len(seen), "groups,", hits, "with full equality")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    pairs = matrices()
    separated(pairs, 1)
    separated(pairs, 2)
    crossed(pairs)
