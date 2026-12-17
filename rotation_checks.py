"""Exact checks for the ternary maps, truncated vector fields and phases.

Run with Python 3.10+ and SymPy. The transfer and Jacobian identities are
symbolic. The compositions, Lie ranks and Wronskians cover finite samples.
A full rank modulo a prime certifies full rank in characteristic zero.
"""
from itertools import product
from math import comb

from sympy import Add, Matrix, cancel, diag, expand, symbols


def single_step():
    # Z = delta/a^2 = X exp(-2p), q = bc/delta, C = log(c/b)/2
    # up to an additive constant. Check both orientations by multiplication.
    a, b, Z, q = symbols("a b Z q")
    delta = Z*a**2
    c, d = q*delta/b, a*Z*(1+q)

    def block(sign):
        return Matrix([[a, sign*b], [sign*c, d]])

    E = Z*(1+q)**2 - 1/Z
    A, B = 1-Z**2*q*(1+q), 1-E**2
    for sign in (1, -1):
        M = block(1)*block(sign)*block(-1)
        assert cancel(M[0, 0]/a**3 - A) == 0
        assert cancel(M[0, 1]*M[1, 0]/delta**3 - q*B) == 0
        assert cancel(M[1, 0]*b/(M[0, 1]*c) - ((1-E)/(1+E))**sign) == 0

    # Ordinary differential of (3p + log A, qB), then change q to log q
    # in source and target. At fixed X the p derivative is -2Z d/dZ.
    J = Matrix([[3-2*Z*A.diff(Z)/A, A.diff(q)/A],
                [-2*Z*q*B.diff(Z), (q*B).diff(q)]])
    logarithmic = diag(1, 1/(q*B))*J*diag(1, q)
    assert cancel(logarithmic.det() - (3+4*q/B)) == 0
    print("Both matrix orientations and logarithmic Jacobian verified symbolically")

    def terms(entry):
        for term in Add.make_args(expand(entry.subs(q, 0))):
            value, power = term.as_coeff_exponent(Z)
            if value:
                assert value.is_Integer and power.is_Integer
                yield int(power), int(value)

    return [[list(terms(J[i, j])) for j in range(2)] for i in range(2)]


def linear_checks(step, limit):
    # Apply the differential along q=0 to (0,1). At the next step
    # Z becomes Z^3. At the initial p=0 this gives Laurent series in X.
    slopes = [{}, {0: 1}]
    for m in range(1, limit+1):
        out = [{}, {}]
        for i, j in product(range(2), repeat=2):
            for shift, factor in step[i][j]:
                for k, v in slopes[j].items():
                    degree = k+shift*3**(m-1)
                    out[i][degree] = out[i].get(degree, 0)+factor*v
        slopes = out
        # Expand P_m independently by choosing one term in each factor.
        P = {}
        for digits in product((-1, 0, 1), repeat=m):
            degree = sum(2*d*3**j for j, d in enumerate(digits))
            zeros = digits.count(0)
            assert degree not in P
            P[degree] = 3**zeros * (-1)**(m-zeros)
        assert P[0] == 3**m and slopes[1] == P
        # Clear the common denominator 3^m of [q](p_m/3^m) and P_+/3^m.
        assert slopes[0] == {k: v for k, v in P.items() if k > 0}
    print(f"Both q-linear coefficients verified for m=1..{limit}")


MOD = 2**61-1


def insert(pivots, vector):
    """Reduce a sparse vector and return the normalized new row, if any."""
    row = {k: v % MOD for k, v in vector.items() if v % MOD}
    while row:
        k = min(row)
        if k not in pivots:
            inverse = pow(row[k], -1, MOD)
            pivots[k] = {j: v*inverse % MOD for j, v in row.items()}
            return pivots[k]
        factor = row[k]
        for j, v in pivots[k].items():
            entry = (row.get(j, 0)-factor*v) % MOD
            if entry:
                row[j] = entry
            else:
                row.pop(j, None)
    return None


def bracket(seed, row, order):
    # (i,j,a) means p^i q^j times the derivative in direction a,
    # numbered p, q, C_1, C_2. All coefficients are independent of C.
    i, j, a = seed
    result = {}
    for (k, ell, b), value in row.items():
        if i+j+k+ell-1 > order:
            continue
        for axis, target, powers, sign in ((a, b, (k, ell), 1), (b, a, (i, j), -1)):
            if axis < 2 and powers[axis]:
                key = i+k-(axis == 0), j+ell-(axis == 1), target
                result[key] = result.get(key, 0)+sign*value*powers[axis]
    return result


def lie_rank(order, phases):
    target = {(i, j, a) for i in range(order+1) for j in range(order+1-i)
              for a in range(2+phases) if j or (a >= 2 and i)}
    seeds = [(0, 1, 0)] + [(r, 1, 1) for r in range(order)]
    if order >= 2:
        seeds.append((0, 2, 1))
    seeds += [(r, 0, a) for a in range(2, 2+phases) for r in range(1, order+1)]
    pivots = {}
    pending = [insert(pivots, {s: 1}) for s in seeds]
    # Iterated brackets with the generators span the Lie closure by Jacobi.
    while pending:
        row = pending.pop()
        assert row.keys() <= target
        for seed in seeds:
            new = insert(pivots, bracket(seed, row, order))
            if new:
                pending.append(new)
    assert pivots.keys() == target
    return len(pivots)


def wronskian(turns, width=3, x=17):
    """Check X^(a*3^g) R^b, 0 <= a,b < width, for g = len(turns).

    R is the product of ((1-U+1/U)/(1+U-1/U))^turns[j], U=X^(3^j).
    An exponent of zero omits that digit from the product.
    """
    # At X=x(1+t), work modulo t^(width^2). The coefficient rows
    # differ from ordinary derivative rows by the units x^k/k!.
    size = width**2

    def power(n):
        value = pow(x, n, MOD)
        return [value*comb(n, k) % MOD for k in range(size)]

    def mul(u, v):
        return [sum(u[j]*v[k-j] for j in range(k+1)) % MOD for k in range(size)]

    # Write R=F/G, clearing the negative powers within each factor.
    F = G = one = power(0)
    for j, sign in enumerate(turns):
        if sign:
            u, v = power(3**j), power(2*3**j)
            F = mul(F, [a+sign*(b-c) for a, b, c in zip(u, one, v)])
            G = mul(G, [a-sign*(b-c) for a, b, c in zip(u, one, v)])
    assert F[0] and G[0]
    # Multiplying all functions by G^(width-1) preserves jet rank.
    fp, gp = [one], [one]
    for _ in range(width-1):
        fp.append(mul(fp[-1], F))
        gp.append(mul(gp[-1], G))
    pivots = {}
    for a, b in product(range(width), repeat=2):
        column = mul(power(a*3**len(turns)), mul(fp[b], gp[width-1-b]))
        insert(pivots, dict(enumerate(column)))
    assert len(pivots) == size, (turns, len(pivots))


def phase_checks():
    count = 0
    for g in range(1, 6):
        for turns in product((-1, 0, 1), repeat=g):
            if any(turns):
                wronskian(turns)
                count += 1
    print(f"Rank 9 for all {count} nonempty signed subsets at g=1..5")
    for g in (8, 16, 32, 64, 128):
        for signs in product((-1, 1), repeat=3):
            turns = [0]*g
            for j, sign in zip((g//4, g//2, g-1), signs):
                turns[j] = sign
            wronskian(turns, width=5)
    print("Rank 25 for 40 sparse signed subsets at g=8,16,32,64,128")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    linear_checks(single_step(), 10)
    for phases in (1, 2):
        ranks = [lie_rank(n, phases) for n in range(1, 13)]
        print(f"Full Lie ranks for {phases} phase coordinate(s), N=1..12", ranks)
    phase_checks()
