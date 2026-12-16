"""Pointwise stress test for the polynomial order-raising theorem.

Use the raw-moment algorithm of paths.py, independent of results.py.
All reductions are exact in Z[r]/(r^4+r^2-1).
"""
from math import factorial
from paths import signs, lift, response, even_moments, check


def reduce_mod(coeff):
    p = list(coeff) + [0] * 4
    for i in range(len(p) - 1, 3, -1):
        p[i - 4] += p[i]
        p[i - 2] -= p[i]
    return tuple(p[:4])


def test():
    x, y = lift(*lift(signs("++"), signs("+-")))
    p, q = response(x), response(y)
    m, n = even_moments(x, 5), even_moments(y, 5)
    for k in range(1, 6):
        row = [p.get((i, k), 0) - q.get((i, k), 0) for i in range(72)]
        rem = reduce_mod(row)
        goal = (0,) * 4 if k < 5 else (30980096, -117379072, -50126848, 189923328)
        check(rem == goal, "wrong reduced response coefficient")
        raw = reduce_mod([a-b for a, b in zip(m[k], n[k])])
        check(raw == tuple(factorial(2*k)*c for c in goal), "raw moment mismatch")
        print("z degree", k, "remainder in increasing powers of r", rem)
    print("At the positive root the first unequal cumulant has order 10.")


if __name__ == "__main__":
    test()
