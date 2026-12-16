"""Check all sign-normalized response classes through length 12.

Run with 'python orbits.py' using Python 3.10+ and SymPy. Put results.py
and partners.py next to this script.

The exhaustive reference classes use F_edges, which sums signed edge
subsets by their size and number of runs. It never factors G or calls
the slot recurrence. Every member of every class is tested as input.
The length-36 check is a single constructed example, not an enumeration.
"""

from collections import defaultdict
from itertools import product

import sympy as sp

from partners import partners
from results import F_edges, H, fg, neg, printword, string, tensor


def check_class(word, expected):
    actual = partners(word)
    if actual != expected:
        missing = sorted(map(printword, expected - actual))
        extra = sorted(map(printword, actual - expected))
        raise AssertionError(f"{printword(word)}: missing={missing}, extra={extra}")


def exhaustive():
    total = 0
    print("length  words  classes  largest_class")
    for n in range(1, 13):
        groups = defaultdict(set)
        for tail in product((1, -1), repeat=n - 1):
            word = (1,) + tail
            edge_poly = F_edges(word)
            assert edge_poly == fg(word)[0], printword(word)
            groups[frozenset(edge_poly.items())].add(word)
        for group in groups.values():
            for word in group:
                check_class(word, group)
        count = sum(map(len, groups.values()))
        assert count == 2 ** (n - 1)
        total += count
        print(f"{n:6d}  {count:5d}  {len(groups):7d}  {max(map(len, groups.values())):13d}")
    print(f"Passed all {total} sign-normalized inputs through length 12.")


def special_cases():
    check_class((-1,), {(1,)})
    r, z = sp.symbols("r z")
    block = string("++--")
    for word, formula in [
        (block, (1 - r) * (1 + r)**2),
        (string("++++----"), (1 - r) * (1 + r)**2 * (1 + r**2 + 2*r*z)**2),
    ]:
        poly = sp.Poly.from_dict(fg(word)[1], (r, z), domain=sp.ZZ)
        assert poly == sp.Poly(formula, r, z, domain=sp.ZZ)
        # These repeated factors are self-reciprocal up to a sign.
        check_class(neg(word), {word})

    # A repeated (1+r) coexists with two independently reversible factors.
    # The two orientations of ++- are normalized to start with +.
    orientations = (H, neg(H[::-1]))
    expected = {tensor(a, tensor(b, block)) for a, b in product(orientations, repeat=2)}
    source = tensor(H, tensor(H, block))
    assert len(expected) == 4
    reference = F_edges(source)
    assert all(F_edges(w) == reference for w in expected)
    poly = sp.Poly.from_dict(fg(source)[1], (r, z), domain=sp.ZZ)
    assert poly.rem(sp.Poly((1+r)**2, r, z, domain=sp.ZZ)).is_zero
    check_class(source, expected)
    print("Passed sign, repeated-factor and four-partner length-36 checks.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are enabled.")
    exhaustive()
    special_cases()
