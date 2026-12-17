"""Odd lengths: autocorrelation classes and full-response subgroups.

Run python odd_classes.py with Python 3.10+, SymPy and assertions enabled.
Words have first sign +1. Coefficients of S are in increasing degree.
"""
from collections import defaultdict
from itertools import product
from math import prod

import sympy as sp

from results import F_edges, H, corr, fg, string, tensor

r, z = sp.symbols("r z")
ONE = sp.Poly(1, r, domain=sp.ZZ)


def normalized(p):
    assert abs(p.nth(0)) == abs(p.LC()) == 1
    return p * p.nth(0)


def reverse(p):
    return normalized(sp.Poly.from_list(p.all_coeffs()[::-1], r, domain=sp.ZZ))


def components(s):
    """Return all connected components, including inactive ones."""
    assert s[0] == 1 and len(s) % 2 == 1
    poly = sp.Poly.from_list(s[::-1], r, domain=sp.ZZ)
    assert poly.set_modulus(2).is_sqf
    factors = poly.factor_list()[1]
    assert all(e == 1 for _, e in factors)
    parts = [normalized(f) for f, _ in factors]
    residues = [f.set_modulus(2) for f in parts]
    mirrors = [reverse(f).set_modulus(2) for f in parts]
    todo = set(range(len(parts)))
    blocks = []
    while todo:
        stack = [todo.pop()]
        block = ONE
        while stack:
            i = stack.pop()
            block *= parts[i]
            linked = {j for j in todo if residues[i].gcd(mirrors[j]).degree() > 0}
            stack.extend(linked)
            todo -= linked
        assert block.set_modulus(2) == reverse(block).set_modulus(2)
        blocks.append(block)
    assert prod(blocks, start=ONE) == poly
    return blocks


def autocorrelation_cube(s, blocks):
    choices = [(b, reverse(b)) if reverse(b) != b else (b,) for b in blocks]
    dim = sum(len(c) == 2 for c in choices)
    assert 3**dim <= len(s)
    cube = {}
    for picked in product(*choices):
        mask = frozenset(i for i, b in enumerate(picked) if b != blocks[i])
        word = tuple(map(int, prod(picked, start=ONE).all_coeffs()[::-1]))
        assert word[0] == 1 and set(word) <= {-1, 1} and corr(word) == corr(s)
        cube[mask] = word
    assert len(cube) == len(set(cube.values())) == 2**dim
    for mask, word in cube.items():
        assert all(word[j] == s[j]*prod(s[j]*cube[frozenset([i])][j] for i in mask)
                   for j in range(len(s)))
    return cube


def response_groups(s, blocks):
    """Specialize each integer bivariate factor independently and check its blocks."""
    g = sp.Poly.from_dict(fg(s)[1], (r, z), domain=sp.ZZ)
    unused = set(range(len(blocks)))
    groups = []
    for p, exponent in g.factor_list()[1]:
        assert exponent == 1
        f = normalized(p.eval(z, 0))
        covered = {i for i in unused if f.rem(blocks[i]).is_zero}
        assert covered and prod((blocks[i] for i in covered), start=ONE) == f
        unused -= covered
        group = frozenset(i for i in covered if blocks[i] != reverse(blocks[i]))
        opposite = sp.Poly.from_dict({(p.degree(r)-i, j): c for (i, j), c in p.terms()},
                                     (r, z), domain=sp.ZZ)
        assert bool(group) == (p != opposite and p != -opposite)
        if group:
            groups.append(group)
    assert not unused
    return groups


def check(s, reference=None, tensor_power=None):
    blocks = components(s)
    cube = autocorrelation_cube(s, blocks)
    if reference is not None:
        assert set(cube.values()) == reference
    if tensor_power is None:
        groups = response_groups(s, blocks)
        masks = {frozenset().union(*subset) for subset in
                 product(*[((), g) for g in groups])}
    else:
        # Skip bivariate factorization for the largest tensor example.
        assert len(cube) == 2**tensor_power and len(s) == 3**tensor_power
        masks = set(cube)
    target = F_edges(s)
    assert masks == {m for m, w in cube.items() if F_edges(w) == target}
    return len(cube), len(masks)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    for n in range(1, 12, 2):
        bins = defaultdict(set)
        for tail in product((1, -1), repeat=n-1):
            s = (1,) + tail
            bins[corr(s)].add(s)
        for orbit in bins.values():
            for s in orbit:
                check(s, reference=orbit)
        print(f"n={n:2}: {2**(n-1)} inputs, {len(bins)} autocorrelation classes")
    h3 = tensor(H, tensor(H, H))
    print("length, autocorrelation size, full-response size")
    for s, expected in [
        (string("+-----++++-++++"), (4, 4)),
        (string("+++++--++--+-+-"), (4, 2)),
        (string("+-+-+--+----++++++-+-+-++-+"), (4, 2)),
        (h3, (8, 8)),
        (tensor(H, h3), (16, 16)),
    ]:
        counts = check(s, tensor_power=4 if len(s) == 81 else None)
        assert counts == expected
        print(len(s), *counts)


if __name__ == "__main__":
    main()
