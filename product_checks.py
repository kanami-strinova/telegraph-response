"""Exact Kronecker product checks. Python 3.10+, standard library only."""
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import comb, inf

from order10 import decode, rows
from results import A, B, U, V, F, F_edges, corr, lift, minus, mult, tensor


@cache
def first(s, t):
    """First differing z row by slot transfer, indexed by powers of r."""
    diff = minus(F(s), F(t))
    k = min((j for i, j in diff), default=inf)
    return k, {i: v for (i, j), v in diff.items() if j == k}


def prediction(a, b, u, v):
    m, n = len(a), len(u)
    ko, outer = first(a, b)
    ki, inner = first(u, v)
    k = min(ko, ki)
    result = [0] * (m*n)
    if outer and ko == k:
        # The outer substitution contributes P_u(r)^k D_outer(r^n).
        ac = corr(u)
        pu = {(i, 0): ac[abs(i)] for i in range(1-n, n)}
        scaled = {(h*n, 0): x for h, x in outer.items()}
        for (i, _), c in mult(scaled, *([pu]*k)).items():
            assert 0 < i < m*n
            result[i] += c
    if ki == k:
        for h, c in enumerate(corr(b)):
            for i, x in inner.items():
                result[h*n+i] += c*x
                if h:
                    result[h*n-i] += c*x
    assert any(result) == (k != inf)
    return k, result


def exhaustive(limit=12):
    # Group ALL words with positive first sign, without imposing block structure.
    words, classes, response = {}, defaultdict(set), {}
    for size in range(1, limit+1):
        words[size] = [(1,) + t for t in product((1, -1), repeat=size-1)]
        for s in words[size]:
            response[s] = F_edges(s)
            classes[size, frozenset(response[s].items())].add(s)

    def partners(s):
        return classes[len(s), frozenset(response[s].items())]

    tested = pairs = 0
    for m in range(2, limit//2+1):
        for n in range(2, limit//m+1):
            factors = list(product(words[m], words[n]))
            for a, u in factors:
                expected = {tensor(b, v) for b in partners(a) for v in partners(u)}
                assert partners(tensor(a, u)) == expected
                tested += 1
            for (a, u), (b, v) in combinations(factors, 2):
                k, pred = prediction(a, b, u, v)
                diff = minus(response[tensor(a, u)], response[tensor(b, v)])
                assert min((j for i, j in diff), default=inf) == k
                assert [diff.get((i, k), 0) for i in range(m*n)] == pred
                pairs += 1
    print(len(response), "words,", tested, "product class checks,", pairs, "pair checks")


def longer():
    # Both factors change. Use packed edge sums independent of slot transfer.
    p, q = lift(U, V)
    assert first(p, q)[0] == 2 and first(A, B)[0] == 3
    for (a, b), (u, v) in product([(p, q), (A, B)], repeat=2):
        k, pred = prediction(a, b, u, v)
        size = len(a)*len(u)
        width = (4*max(comb(size, 2*j) for j in range(k+1))).bit_length()
        left = rows(tensor(a, u), k, width)
        right = rows(tensor(b, v), k, width)
        assert left[:-1] == right[:-1]
        assert decode(left[k]-right[k], size, width) == pred
        print(len(a), "x", len(u), "first unequal cumulant order", 2*k)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    exhaustive()
    longer()


if __name__ == "__main__":
    main()
