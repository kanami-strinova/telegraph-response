"""Finite checks for the classification at autocorrelation deficit one.

Python 3.10+, standard library. Run python deficit_checks.py with
assertions enabled. All prefix equations and graph edges use exact
arithmetic. The modular rank tests supply a second check for the
nine-slot calculation. The last scan is for the general obstruction.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product

SIGNS = (1, -1)


def masks(h):
    """All nonzero symmetric bit strings with zero endpoints, h odd."""
    for middle in product((0, 1), repeat=h//2):
        if any(middle):
            yield (0,)+middle+middle[-2::-1]+(0,)


def solve(rows, d):
    """Solve for d internal coefficients over the rationals.

    Inconsistent and nonunique systems both return None. For a genuine
    irreducible active factor the cross-product argument proves uniqueness.
    """
    pivots = {}
    for row in rows:
        a = list(map(Fraction, row))
        for i in range(d):
            if a[i] == 0:
                continue
            if i in pivots:
                a = [c-a[i]*b for c, b in zip(a, pivots[i])]
            else:
                pivots[i] = [c/a[i] for c in a]
                break
        else:
            if a[-1]:
                return None
    if len(pivots) != d:
        return None
    v = [0]*d
    for i in reversed(range(d)):
        v[i] = pivots[i][-1]-sum(b*c for b, c in zip(pivots[i], v))
    if all(x.denominator == 1 for x in v):
        return tuple(map(int, v))
    return None


def candidates(d, mask):
    """Reconstruct P from the first d+1 signs. P[0]=1, P[d]=e."""
    for suffix in product(SIGNS, repeat=d):
        u = (1,)+suffix
        v = [a*(-1)**b for a, b in zip(u, mask)]
        for e in SIGNS:
            rows = []
            for k in range(1, d+1):
                row = [0]*(d+1)
                for j in range(k+1):
                    row[d-j] += u[k-j]*e
                    row[j] -= v[k-j]
                rows.append(row[1:d]+[-row[0]-e*row[d]])
            inside = solve(rows, d-1)
            if inside is None:
                continue
            p = (1,)+inside+(e,)
            if all(w % 2 == int(d == 8 or j % 3 == 0)
                   for j, w in enumerate(p)):
                yield p


def reversal(p):
    return tuple(p[-1]*v for v in p[::-1])


def reachable(graph, zero):
    seen = {zero}
    todo = [zero]
    while todo:
        for target in graph[todo.pop()]:
            if target not in seen:
                todo.append(target)
                seen.add(target)
    return seen


def graph_check(p, mask):
    """Enumerate all allowed nine-letter transitions, including negatives."""
    d = len(p)-1
    zero = (0,)*d
    forward, backward = defaultdict(set), defaultdict(set)
    loops = []
    pr = reversal(p)
    changes = [[a-(-1)**b*c for a, c in zip(pr, p)] for b in mask]
    for u in product(SIGNS, repeat=9):
        r = [0]*(d+9)
        for i, sign in enumerate(u):
            for j, coeff in enumerate(changes[i]):
                r[i+j] += sign*coeff
        if any(r[d:9]):
            continue
        source, target = tuple(-a for a in r[:d]), tuple(r[9:])
        forward[source].add(target)
        backward[target].add(source)
        if source == target == zero:
            loops.append(u)
    assert reachable(forward, zero) & reachable(backward, zero) == {zero}
    if len(loops) == 2:
        assert all(a == -b for a, b in zip(*loops))
    if len(loops) == 8:
        assert p in ((1, 0, 0, 1, 0, 0, -1), (1, 0, 0, -1, 0, 0, -1))
        assert all(u[3:6] == tuple(p[3]*v for v in u[:3]) and
                   u[6:] == tuple(-v for v in u[:3]) for u in loops)
    return len(loops)


def rank_at_two(p, mask):
    """Columns of W(T) - diag(mask) P(T), T^9=2 mod 1009."""
    w = [(s-r)//2 for s, r in zip(p, reversal(p))]
    pivots = {}
    for j in range(9):
        v = [0]*9
        for i, b in enumerate(p):
            k = (i+j) % 9
            v[k] = (w[i]-mask[k]*b)*2**((i+j)//9) % 1009
        for i in range(9):
            if not v[i]:
                continue
            if i not in pivots:
                pivots[i] = [b*pow(v[i], -1, 1009) % 1009 for b in v]
                break
            v = [(a-v[i]*b) % 1009 for a, b in zip(v, pivots[i])]
    return len(pivots)


def constant_solution(p, mask):
    """Look for a nonzero solution independent of the block variable."""
    for f in ([(1,)] if len(p) == 9 else [(1, a, 1) for a in SIGNS]):
        if all(sum(f[j]*(reversal(p)[i-j]-(-1)**mask[i]*p[i-j])
                   for j in range(len(f)) if 0 <= i-j < len(p)) == 0
               for i in range(9)):
            return True
    return False


def rank_check(p, mask, loops):
    r = rank_at_two(p, mask)
    exceptional = False
    if r == 9:
        assert not loops
    elif r == 8:
        if not constant_solution(p, mask):
            exceptional = True
            # One orientation has a real zero strictly inside |x| <= 1/2.
            assert not loops and any(
                sum(t*s**i*2**(len(p)-1-i) for i, t in enumerate(q)) < 0
                for q in (p, reversal(p)) for s in SIGNS)
    else:
        assert r == 6
        if len(p) == 7:
            assert loops == 8
        else:
            assert mask == (0, 1, 0)*3 and all(abs(t) == 1 for t in p)
            assert p[3:6] not in (p[:3], tuple(-a for a in p[:3]))
            assert loops == 2
    return r, exceptional


def certificates():
    for d in (6, 8):
        table, ranks = Counter(), Counter()
        exceptions = 0
        for mask in masks(9):
            for p in sorted(set(candidates(d, mask))):
                loops = graph_check(p, mask)
                table[loops] += 1
                rank, exceptional = rank_check(p, mask, loops)
                ranks[rank] += 1
                exceptions += exceptional
        print(f"d={d}, candidates {sum(table.values())}, "
              f"zero loops {dict(table)}, ranks {dict(ranks)}", flush=True)
        assert table == ({0: 8, 2: 44, 8: 2} if d == 6 else {0: 78, 2: 188})
        assert ranks == ({6: 2, 8: 48, 9: 4} if d == 6 else {6: 12, 8: 222, 9: 32})
        assert exceptions == (4 if d == 6 else 0)


def full_columns(mask, degree):
    """Rank h-1 over F2[u]/(u^degree + u^(degree/2) + 1).

    Column zero is zero. Test independence of each remaining column
    and its first degree-1 shifts by u as binary column vectors.
    Bit i+h*k encodes the coefficient of u^k in row i.
    """
    h = len(mask)
    pivots = {}
    size = h*degree
    for j in range(1, h):
        v = sum((mask[i] ^ mask[(i-j) % h]) << (i+h*(i < j))
                for i in range(h))
        for _ in range(degree):
            w = v
            while w:
                k = w.bit_length()
                if k in pivots:
                    w ^= pivots[k]
                else:
                    pivots[k] = w
                    break
            else:
                return False
            v <<= h
            top = v >> size
            v ^= (top << size) ^ (top << (size//2)) ^ top
    return True


def mask_scan():
    bad = [n for n in masks(9) if not full_columns(n, 6)]
    assert set(bad) == {(0, 1, 0)*3, (0, 0, 0, 1, 1, 1, 0, 0, 0)}
    counts = Counter((full_columns(m, 6), full_columns(m, 18))
                     for m in masks(27))
    assert counts == {(True, True): 7085, (False, True): 969,
                      (True, False): 6, (False, False): 131}
    print("Full column rank at orders (9,27) for h=27:", dict(counts))


def response(s):
    """Direct edge-subset recurrence over Z, retaining all coefficients."""
    a = {(0, 0, 0): 1}
    for p, q in zip(s, s[1:]):
        b = defaultdict(int)
        for (r, k, last), v in a.items():
            b[r, k, 0] += v
            b[r+1, k+1-last, 1] += p*q*v
        a = b
    return tuple(tuple(a.get((r, k, 0), 0)+a.get((r, k, 1), 0)
                       for r in range(len(s))) for k in range(len(s)//2+1))


def classification_check(a):
    """Generate the predicted words and group on actual F polynomials."""
    assert 1 <= a <= 3
    groups = defaultdict(list)
    seen = set()
    tables = [(1,)+v for v in product(SIGNS, repeat=8)]
    allowed = []
    for t in tables:
        rank_one = all(t[i+3*j] == t[i]*t[3*j]
                       for i in range(3) for j in range(3))
        if not rank_one and t != tuple(t[-1]*v for v in reversed(t)):
            allowed.append(t)
    assert len(allowed) == 228
    options = [((), (1,))]
    options.extend(((i,), (1, b, 1)) for i in range(a) for b in SIGNS)
    options.extend(((i, j), t) for i in range(a) for j in range(i+1, a)
                   for t in allowed)
    digits = [tuple((k//3**j) % 3 for j in range(a)) for k in range(3**a)]
    for used, base in options:
        remaining = [j for j in range(a) if j not in used]
        for signs in product(SIGNS, repeat=len(remaining)):
            s = []
            for row in digits:
                v = base[sum(3**i*row[j] for i, j in enumerate(used))]
                for j, b in zip(remaining, signs):
                    v *= (1, b, -1)[row[j]]
                s.append(v)
            s = tuple(s)
            assert s not in seen
            seen.add(s)
            f = response(s)
            groups[f[1]].append(f)
    sizes = Counter(map(len, groups.values()))
    assert sizes == {2**a: 1, 2**(a-1): 2*a+57*a*(a-1)}
    full = 0
    for group in groups.values():
        assert len({f[:3] for f in group}) == len(set(group))
        full += sum(t >= 2**(a-1) for t in Counter(group).values())
    assert full == 1+2*a+114*(a-1)+6*(a-1)*(a-2)
    print(f"a={a}, {len(seen)} predicted words, A_1={len(groups)}, T_1={full}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    certificates()
    mask_scan()
    for a in range(1, 4):
        classification_check(a)
