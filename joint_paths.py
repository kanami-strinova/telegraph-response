"""Certified checks for several independent continuous-time telegraph sources.

No factorization over independent sources, two-state root formulas, or
response-polynomial substitutions are used in the calculation.

Three independent stationary sign processes flip at rates (1,2,2), with
weights (1,-2,1), coupling g=1 and slot duration 1/144. Thus two sources
are at zero square-root frequency. Their ratios gamma/|weight| agree.
All tested series use integer arithmetic, with a rigorous rational tail
bound for the inequalities at the specified duration.
"""
from fractions import Fraction
from math import comb, factorial


GAMMA = (1, 2, 2)
C = (1, -2, 1)
TAU = Fraction(1, 144)
DEGREE = 64
SIZE = 1 << len(GAMMA)
SHIFT = sum(GAMMA)
NORM = SHIFT + sum(map(abs, C))


def word(s):
    assert set(s) <= set('+-')
    return tuple(1 if x == '+' else -1 for x in s)


def generator(sign):
    """Feynman-Kac generator plus SHIFT times the identity.

    Work on subsets T of the three bits. The Walsh basis of the joint
    process diagonalizes its Markov generator with eigenvalues
    -2 sum_{i in T} gamma_i. Multiplication by the i-th bit toggles i.
    Conjugating by diag(i**|T|) makes the generator real and integral.
    """
    for t in range(SIZE):
        d = SHIFT - 2*sum(x for i, x in enumerate(GAMMA) if (t >> i) & 1)
        row = [(t, d)]
        for i, x in enumerate(C):
            v = sign*x if (t >> i) & 1 else -sign*x
            row.append((t ^ (1 << i), v))
        assert sum(abs(v) for _, v in row) <= NORM
        yield row


M = {s: list(generator(s)) for s in (-1, 1)}
BINOM = [[comb(j, h) for h in range(j+1)] for j in range(DEGREE+1)]


def derivatives(s):
    """Return derivatives at tau=0 of exp(SHIFT*n*tau) times coherence.

    Multiplication by exp(tau*A) sends the j-th derivative to
    sum_h binomial(j,h) A**h times the old (j-h)-th derivative.
    Descending j and Horner evaluation give the formula in place.
    """
    v = [[0]*SIZE for _ in range(DEGREE+1)]
    v[0][0] = 1
    for sigma in reversed(s):
        rows = M[sigma]
        for j in range(DEGREE, 0, -1):
            tmp = v[0]
            for h in range(j-1, -1, -1):
                c, old = BINOM[j][h], v[j-h]
                tmp = [c*x + sum(w*tmp[k] for k, w in row)
                       for x, row in zip(old, rows)]
            v[j] = tmp
    return [row[0] for row in v]


def bound(n):
    x = n*TAU*NORM
    m = DEGREE+1
    assert x < m+1
    # One exponential-series remainder for each of the two words.
    return 2*x**m/factorial(m)/(1-x/(m+1))


def check(a, b, same):
    n = len(a)
    assert n == len(b)
    diff = [x-y for x, y in zip(derivatives(a), derivatives(b))]
    if same:
        assert not any(diff)
        print(n, 'slots: equal derivatives through', DEGREE)
        return
    approx = sum(c*TAU**j/factorial(j) for j, c in enumerate(diff))
    err = bound(n)
    assert abs(approx) > err
    print(n, 'slots: shifted difference', float(approx), 'error <=', float(err))


def lift(u, v):
    x, y = tuple(-t for t in u), tuple(-t for t in v)
    return u+u+x+v+v+y, x+u+u+y+v+v


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions are enabled.')
    check(word('++-++---+'), word('++---+--+'), True)
    u, v = word('-+-+'), word('+--+')
    check(*lift(u[::-1], v[::-1]), False)
    check(word('++++--++++------++' '+-+--++-+--+-+-++-' '----++----++++++--'),
          word('--++++--++++++----' '-++-+--++-+-+--+-+' '++----++------++++'), False)
    u, v = lift(u, v)
    check(*lift(u[::-1], v[::-1]), False)
