"""Finite certificates for the two separation lemmas in stack.tex.

Python 3.10+ with assertions enabled. All Laurent products are exact.
Only the rank lower bounds use reduction modulo 1009.
"""
from collections import Counter
from itertools import product

PRIME = 1009
ONE = {0: 1}


def add(*terms):
    p = Counter()
    for t in terms:
        p.update(t)
    return {i: a for i, a in p.items() if a}


def mul(*terms):
    p = ONE
    for t in terms:
        r = Counter()
        for i, a in p.items():
            for j, b in t.items():
                r[i+j] += a*b
        p = r
    return p


def times(p, a):
    return {i: a*v for i, v in p.items()}


def negstar(p):
    return {-i: -v for i, v in p.items()}


def parts(b):
    """P_b, its positive part and each P_b times the jth term of f."""
    factors = [{0: 3, 2*3**j: -1, -2*3**j: -1} for j in range(b)]
    cleared = []
    for j in range(b):
        q = 3**j
        prev = mul(*factors[:j])
        assert prev[0] == q
        num = add({i-q: a for i, a in prev.items() if i >= 0},
                  {i+q: -a for i, a in prev.items() if i < 0})
        cleared.append(mul(num, *factors[:j], *factors[j+1:]))
    p = mul(*factors)
    assert p[0] == 3**b
    return p, {i: v for i, v in p.items() if i > 0}, cleared


def columns(p, lo, hi, size):
    """Residues of X^shift p(X), setting X^size = 2."""
    for shift in range(lo, hi+1):
        col = [0]*size
        for i, a in p.items():
            q, r = divmod(i+shift, size)
            col[r] += a*pow(2, q, PRIME)
        yield col


def rank(cols):
    pivots = {}
    for col in cols:
        v = [a % PRIME for a in col]
        for i in range(len(v)):
            a = v[i]
            if a == 0:
                continue
            if i not in pivots:
                v_inv = pow(a, -1, PRIME)
                pivots[i] = [t*v_inv % PRIME for t in v]
                break
            v = [(t-a*b) % PRIME for t, b in zip(v, pivots[i])]
    return len(pivots)


def ranks(b):
    p, pos, terms = parts(b)
    size = 3**b
    counts = Counter()
    for mask in product((-1, 0, 1), repeat=b):
        if b == 2 and not mask[1]:
            continue
        f = add(*(times(t, e) for t, e in zip(terms, mask)))
        h = negstar(f)
        low = list(columns(p, -1, 0, size) if b == 2
                   else columns(p, -2, 1, size))
        low.extend(columns(f, -1, 1, size))
        low.extend(columns(h, -2, 0, size))
        r = rank(low)
        if b == 2:
            assert r == 8
            counts[(r,)] += 1
        else:
            high = list(columns(mul(p, pos), -2, 1, size))
            high.extend(columns(mul(p, {-i: v for i, v in pos.items()}),
                                -2, 1, size))
            s = rank(low+high)
            assert r == (10 if any(mask[1:]) else 8 if mask[0] else 4)
            assert s == r+8
            counts[(r, s)] += 1
    assert sum(counts.values()) == (6 if b == 2 else 27)
    print(f"b={b}, rank tuples and mask counts:", dict(counts))


def outer():
    """Weight the four indicated bands, with no specialization or modulus."""
    p, _, (a, b) = parts(2)
    weights = {0: 10, 2: 7, 6: 30, 8: 21}

    def row(poly, start, length):
        return [sum(v*weights.get(i+j, 0) for i, v in poly.items())
                for j in range(start, start+length)]

    assert row(p, -1, 2) == [0, 0]
    assert row(a, -1, 3) == [0, 0, 0]
    assert row(b, -1, 3) == [33, 0, -42]
    for term in (a, b):
        assert row(negstar(term), -2, 3) == [0, 0, 0]
    print("Outer-lag weights give 33 and -42, zero elsewhere")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ranks(2)
    ranks(3)
    outer()
