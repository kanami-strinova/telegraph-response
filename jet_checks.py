"""Rank and long-gap checks for truncated telegraph responses.

Python 3.10+, standard library. The rank computation uses exact arithmetic
in F_9. A difference of residues certifies an upper bound on the order
of a response difference. Equal residues alone never certify equality.
"""


# Encode a + b*phi by a + 3*b, where phi^2 = phi + 1 in characteristic 3.
PHI = 3
FIELD = range(9)


def encode(a, b):
    return a % 3 + 3*(b % 3)


def multiply(u, v):
    b, a = divmod(u, 3)
    d, c = divmod(v, 3)
    return encode(a*c+b*d, a*d+b*c+b*d)


ADD = [[encode(u % 3 + v % 3, u//3 + v//3) for v in FIELD] for u in FIELD]
MUL = [[multiply(u, v) for v in FIELD] for u in FIELD]
NEG = [ADD[u][u] for u in FIELD]
INV = [0] + [MUL[u].index(1) for u in range(1, 9)]


def add_scaled(dest, source, factor):
    for i, value in source.items():
        new = ADD[dest.get(i, 0)][MUL[factor][value]]
        if new:
            dest[i] = new
        else:
            dest.pop(i, None)


def product(a, b, n, y):
    # The input exponents lie between 0 and n-1, so one wrap suffices.
    out = {}
    for i, u in a.items():
        for j, v in b.items():
            k, w = i+j, MUL[u][v]
            if k >= n:
                k, w = k-n, MUL[w][y]
            out[k] = ADD[out.get(k, 0)][w]
    return {k: w for k, w in out.items() if w}


def columns(j, y):
    n = 3**j
    # The middle coefficient 3 vanishes. The other terms have distinct
    # exponents by uniqueness of the balanced ternary expansion.
    terms = {0: 1}
    for r in range(j):
        terms = {i+s*2*3**r: NEG[v] for i, v in terms.items() for s in (1, -1)}
    positive = {i: v for i, v in terms.items() if i > 0}
    negative = {i+n: MUL[INV[y]][v] for i, v in terms.items() if i < 0}
    square = MUL[y][y]
    theta = positive.copy()
    eta = {}
    add_scaled(eta, positive, INV[square])
    for poly in (theta, eta):
        add_scaled(poly, negative, NEG[square])
    for base in ({0: 1}, positive, negative, product(theta, eta, n, y)):
        for k in range(6):
            yield product(base, {k: 1}, n, y)


def rank(vectors):
    pivots = {}
    for vector in vectors:
        while vector:
            i = min(vector)
            if i not in pivots:
                pivots[i] = {}
                add_scaled(pivots[i], vector, INV[vector[i]])
                break
            add_scaled(vector, pivots[i], NEG[vector[i]])
    return len(pivots)


def rank_checks():
    for j in range(5, 9):
        ranks = [rank(columns(j, y)) for y in (PHI, NEG[PHI])]
        assert ranks == [24, 24]
        print(f"j={j}, ranks at phi and -phi: {ranks}")


# Compute the actual slot products at x=17 modulo a prime, truncating
# in y. Repeated blocks reuse the matrices for both overall signs.
X = 17
MOD = 2**61-1


def matrix_product(a, b, degree):
    out = [[0]*(degree+1) for _ in range(4)]
    for i in (0, 1):
        for j in (0, 1):
            c = out[2*i+j]
            for k in (0, 1):
                for p, u in enumerate(a[2*i+k]):
                    if u:
                        for q, v in enumerate(b[2*k+j][:degree+1-p]):
                            c[p+q] += u*v
            c[:] = [v % MOD for v in c]
    return out


def concatenate(blocks, degree):
    matrix = [[1], [0], [0], [1]]
    for block in blocks:
        matrix = matrix_product(matrix, block, degree)
    return matrix


def block_matrix(row, turns, degree):
    def slot(s):
        return [[1], [0, s], [0, X*s], [X]]

    pair = {s: concatenate((slot(s*v) for v in row), degree) for s in (1, -1)}
    for e in turns:
        pair = {s: concatenate((pair[s], pair[s*e], pair[-s]), degree)
                for s in (1, -1)}
    return pair[1]


def response(rows, turns, order):
    degree = 2*order
    blocks = (block_matrix(row, turns, degree) for row in rows)
    return concatenate(blocks, degree)[0][::2]


def lags(row):
    return tuple(sum(a*b for a, b in zip(row, row[k:])) for k in range(1, len(row)))


def check_pair(rows, ell):
    # Exact autocorrelations distinguish ell=1 from ell>=2. In the
    # latter case unequal fourth-order residues certify ell=2.
    if ell == 1:
        assert len(set(map(lags, rows))) > 1
    else:
        assert ell == 2 and len(set(map(lags, rows))) == 1
        assert len({response((row,), (), 2)[2] for row in rows}) > 1
    prefix = (1, -1, -1, 1, -1, 1, -1, 1, -1)
    bound = 2*ell+1
    left, right = [response(rows, prefix+(e,), bound) for e in (1, -1)]
    assert left != right
    first = next(k for k in range(bound+1) if left[k] != right[k])
    length = len(rows)*len(rows[0])*3**(len(prefix)+1)
    print(f"L={len(rows[0])}, length={length}, ell={ell}, certified nu <= {first}")


def pair_checks():
    p = (1, 1, 1)
    check_pair((p, (1, -1, 1), p), 1)
    # Insert one digit between the two axes of a three-by-three sign table.
    table = (p, p, (1, 1, -1))
    a, b = [tuple(s*v for row in table for s in (1, e, -1) for v in row)
            for e in (1, -1)]
    check_pair((a, b, a), 2)


def edge_example():
    from chain_checks import edges
    p, q = (1, 1, 1), (1, -1, 1)
    counts, records = [], []
    for e in (1, -1):
        word = [a*b*c for row in (p, q, p) for a in (1, e, -1)
                for b in (1, 1, -1) for c in row]
        flips = [u != v for u, v in zip(word, word[1:])]
        counts.append(sum(sum(flips[i:i+13]) == 2 for i in range(len(flips)-12)))
        records.append(edges(word, 3, 60))
    left, right = records
    assert counts == [19, 17] and left[:3] == right[:3] and left[3] != right[3]
    print("Length 81: exact first difference at z^3, interval counts", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    rank_checks()
    pair_checks()
    edge_example()
