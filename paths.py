"""Independent exact checks for the discrete symmetric telegraph chain.

Run with Python 3.10 or later. Only the standard library is needed.
The calculation uses noise path counts and raw moments. It does not
import the manuscript's code or use its transfer matrix recurrence.
Lists representing polynomials in r start with the constant coefficient.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, factorial


Word = tuple[int, ...]
Polynomial = list[int]
Response = dict[tuple[int, int], int]


def check(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def signs(text: str) -> Word:
    text = "".join(text.split())
    check(bool(text) and set(text) <= {"+", "-"}, "invalid control word")
    return tuple(1 if char == "+" else -1 for char in text)


A = signs("++++--++++------++ +-+--++-+--+-+-++- ----++----++++++--")
B = signs("--++++--++++++---- -++-+--++-+-+--+-+ ++----++------++++")


def autocorrelation(s: Word) -> list[int]:
    return [sum(x * y for x, y in zip(s, s[d:])) for d in range(len(s))]


def edge_histogram(s: Word, width: int) -> Counter[int]:
    edges = [x != y for x, y in zip(s, s[1:])]
    return Counter(sum(edges[i:i + width]) for i in range(len(s) - width))


def paths(s: Word) -> Counter[tuple[int, int]]:
    """Count paths by (Y, number of noise flips), fixing X_1 = +1.

    Global sign symmetry supplies the omitted paths for every even function
    of Y. The current noise sign is (-1)**flips. Each of the two extensions
    contributes once, irrespective of its probability.
    """
    counts = Counter({(s[0], 0): 1})
    for slot in s[1:]:
        new = Counter()
        for (total, flips), count in counts.items():
            step = slot * (-1) ** flips
            new[total + step, flips] += count
            new[total - step, flips + 1] += count
        counts = new
    marginal = Counter()
    for (_, flips), count in counts.items():
        marginal[flips] += count
    check(all(marginal[m] == comb(len(s) - 1, m) for m in range(len(s))),
          "incorrect number of paths for a given flip count")
    return counts


@cache
def binomial_row(n: int, m: int) -> tuple[int, ...]:
    """Coefficients of (1+t)^(n-m) (1-t)^m."""
    row = [0] * (n + 1)
    for i in range(n - m + 1):
        for j in range(m + 1):
            row[i + j] += comb(n - m, i) * comb(m, j) * (-1) ** j
    return tuple(row)


def response(s: Word) -> Response:
    """Return all nonzero [r^i z^k] F as a dictionary keyed by (i,k).

    For a path with sum Y, exactly (n-Y)/2 of its n signed samples are -1.
    Expand their product of (1+t*s_j*X_j) and keep powers t^(2k) = z^k.
    Paths with m flips have weight (1+r)^(n-1-m) (1-r)^m / 2^(n-1).
    """
    n = len(s)
    rows = [[0] * (n // 2 + 1) for _ in range(n)]
    for (total, flips), count in paths(s).items():
        row = binomial_row(n, (n - total) // 2)
        for k, coefficient in enumerate(row[::2]):
            rows[flips][k] += count * coefficient
    result = {}
    for i in range(n):
        for k in range(n // 2 + 1):
            numerator = sum(row[k] * binomial_row(n - 1, m)[i]
                            for m, row in enumerate(rows))
            value, remainder = divmod(numerator, 2 ** (n - 1))
            check(remainder == 0, "nonintegral response coefficient")
            if value:
                result[i, k] = value
    return result


def even_moments(s: Word, k: int) -> list[Polynomial]:
    """Compute the polynomials E[Y^(2j)] for 0 <= j <= k.

    With Z_i = X_i sum_{h<=i} s_h X_h, we have
    Z_(i+1) = s_(i+1) + epsilon_i Z_i.
    Independence multiplies odd moments of Z_i by r and leaves even ones
    unchanged. Apply the binomial theorem for the shift by the new slot.
    Z_i and the partial sum have the same even powers on every path.
    """
    degrees = range(2 * k + 1)
    shifts = {slot: [[comb(p, j) * slot ** (p - j) for j in range(p + 1)]
                     for p in degrees] for slot in (-1, 1)}
    moments = [[s[0] ** p] for p in degrees]
    for slot in s[1:]:
        weighted = [[0] + row if j % 2 else row + [0]
                    for j, row in enumerate(moments)]
        moments = [
            [sum(c * v for c, v in zip(coefficients, column))
             for column in zip(*weighted[:p + 1])]
            for p, coefficients in enumerate(shifts[slot])
        ]
    return moments[::2]


def first_difference(a: Word, b: Word, k: int) -> Polynomial:
    """Verify first unequal moment 2k and divide its difference by (2k)!.

    Odd moments vanish. At the first difference, the raw moment and the
    cumulant differ by the same amount because all lower moments agree.
    The same quotient is [z^k](F_a-F_b).
    """
    check(len(a) == len(b), "length mismatch")
    left, right = even_moments(a, k), even_moments(b, k)
    check(left[:k] == right[:k], "an earlier moment differs")
    check(left[k] != right[k], "claimed first difference vanishes")
    delta = [x - y for x, y in zip(left[k], right[k])]
    scale = factorial(2 * k)
    check(all(v % scale == 0 for v in delta), "incorrect moment normalization")
    return [v // scale for v in delta]


def product(*factors: Polynomial) -> Polynomial:
    result = [1]
    for factor in factors:
        row = [0] * (len(result) + len(factor) - 1)
        for i, x in enumerate(result):
            for j, y in enumerate(factor):
                row[i + j] += x * y
        result = row
    return result


def lift(u: Word, v: Word) -> tuple[Word, Word]:
    minus_u = tuple(-x for x in u)
    minus_v = tuple(-x for x in v)
    return (u + u + minus_u + v + v + minus_v,
            minus_u + u + u + minus_v + v + v)


def predicted(u: Word, v: Word, d: Polynomial) -> Polynomial:
    """Evaluate the claimed formula for the next leading coefficient."""
    n = len(u)
    padded = d + [0] * (2 * n + 1 - len(d))
    bracket = [x - y for x, y in zip(padded[::-1], padded)]
    out = product([0] * (n + 1) + [4], list(reversed(u)), list(v), bracket)
    return out + [0] * (6 * n - len(out))


def check_54() -> None:
    check(len(A) == len(B) == 54 and sum(A) == sum(B) == 0, "length or sum")
    check(autocorrelation(A) == autocorrelation(B), "autocorrelations differ")
    check(all(edge_histogram(s, 1)[1] == 21 for s in (A, B)), "switch count")
    check([edge_histogram(s, 9)[2] for s in (A, B)] == [13, 12], "edge counts")
    delta = Counter(response(A))
    delta.subtract(response(B))
    terms = {index: v for index, v in delta.items() if v}
    check(len(terms) == 506 and min(k for i, k in terms) == 3, "response support")
    leading = [terms.get((i, 3), 0) for i in range(54)]
    p = product([0] * 11 + [64], *([[1, 0, -1]] * 3),
                [1, 0, -1, 0, 1], [3, 0, 5, 0, 3])
    check(leading == p + [0] * (54 - len(p)), "sixth-order factorization")
    check(leading == first_difference(A, B, 3), "moment and path checks disagree")
    kappa = sum(Fraction(720 * c, 2 ** i) for i, c in enumerate(leading))
    check(kappa == Fraction(1121445, 32768), "sixth cumulant at r = 1/2")
    print("54 slots, nonzero terms in delta F =", len(terms))
    print("[z^3] delta F =", {i: c for i, c in enumerate(leading) if c})
    print("delta kappa_6 at r = 1/2 =", kappa)


def check_hierarchy() -> None:
    u, v = signs("++"), signs("+-")
    expected = [0, 2]
    for k in range(1, 5):
        actual = first_difference(u, v, k)
        check(actual == expected, f"lift coefficient at length {len(u)}")
        print(f"{len(u)} slots, first unequal cumulant order = {2 * k}")
        if k < 4:
            expected = predicted(u, v, actual)
            u, v = lift(u, v)


def coherence(s: Word) -> Fraction:
    """Compute W at r=243/250 and g=pi/3 directly from path probabilities.

    A flip has probability 7/500. For even n, Y is even, so cos(pi*Y/3)
    is 1 for multiples of 6 and -1/2 otherwise.
    """
    check(len(s) % 2 == 0, "even length required")
    n = len(s) - 1
    numerator = sum(count * 493 ** (n - m) * 7 ** m * (2 if y % 6 == 0 else -1)
                    for (y, m), count in paths(s).items())
    return Fraction(numerator, 2 * 500 ** n)


def check_balanced_72() -> None:
    u, v = signs("+-++-+++---+"), signs("+-+----++--+")
    a, b = lift(u, v)
    check(len(a) == len(b) == 72 and sum(a) == sum(b) == 0, "length or sum")
    check(autocorrelation(a) == autocorrelation(b), "autocorrelations differ")
    check(first_difference(a, b, 3) == predicted(u, v, first_difference(u, v, 2)),
          "balanced lift coefficient")
    x, y = coherence(a), coherence(b)
    for exact, rounded in zip((x, y, x - y), (40089575, 33079212, 7010363)):
        check(round(exact * 10 ** 8) == rounded, "finite coupling value")
    print("Balanced 72 slots, W_A, W_B, difference =", float(x), float(y), float(x-y))


if __name__ == "__main__":
    check_54()
    check_hierarchy()
    check_balanced_72()
