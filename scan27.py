"""Independent exhaustive check for words of length 1 through 27.

Keep paths.py in the same folder. Run the following commands from that
folder with Python 3.10 or later. Skip the first if NumPy is installed.

    python -m pip install numpy
    python scan27.py

The largest key array occupies about 128 MiB. Allow at least 256 MiB of
available RAM for the array, temporary buffers, Python and NumPy combined.
The fixed bit widths and buffer bounds are chosen for lengths up to 27.

The output counts unordered pairs of distinct orbits under global sign
change and reversal. Only equality as polynomials in r is tested.
"""

from collections.abc import Iterator

import numpy as np

from paths import Word, check, even_moments, response


CHUNK = 1 << 18
REVERSE_14 = np.array([int(f"{x:014b}"[::-1], 2) for x in range(1 << 14)],
                      dtype=np.uint32)


def sorted_keys(n: int, last: int) -> np.ndarray:
    """Return packed keys, keeping one representative per symmetry orbit.

    Bit j encodes the sign (-1)^bit at slot j, starting at j = 0. Fix the
    low bit to 0. The last bit determines the autocorrelation at lag n-1,
    so separate last-bit groups cannot contain an equal-correlation pair.

    For the sign polynomial S(t) and its reversal R(t), the coefficients
    of S(t)R(t) are the autocorrelations. Matching words must therefore
    have equal S(2)R(2). For word x and raw bit reversal y the product is
    (2^n-1-2x)(2^n-1-2y). Unsigned arithmetic retains its low 64-n bits
    above the n stored word bits. All key collisions are checked exactly.
    """
    check(2 <= n <= 27 and last in (0, 1), "unsupported bit range")
    size = 1 << (n - 2)
    mask = (1 << n) - 1
    # At most 2^floor(n/2) normalized words are fixed by reversal.
    keys = np.empty(size // 2 + (1 << (n // 2)) + 1, dtype=np.uint64)
    count = 0
    for start in range(0, size, CHUNK):
        middle = np.arange(start, min(size, start + CHUNK), dtype=np.uint32)
        x = (middle << 1) | (last << (n - 1))
        y = ((REVERSE_14[x & 16383] << 14) | REVERSE_14[x >> 14]) >> (28 - n)
        # Normalize the reversal to have positive first sign for comparison
        # only. Its raw value is used below for the polynomial product.
        keep = x <= (y ^ (mask * last))
        x = x[keep].astype(np.uint64)
        y = y[keep].astype(np.uint64)
        product = (mask - 2 * x) * (mask - 2 * y)
        keys[count:count + len(x)] = (product << n) | x
        count += len(x)
    keys = keys[:count]
    keys.sort()
    return keys


def tied_pairs(keys: np.ndarray, n: int) -> Iterator[tuple[int, int]]:
    """Enumerate every pair within a tie, including across chunk boundaries."""
    mask = (1 << n) - 1
    for start in range(0, len(keys), CHUNK):
        high = keys[start:start + CHUNK + 1] >> n
        for offset in np.flatnonzero(high[1:] == high[:-1]):
            pos = start + int(offset)
            a = int(keys[pos])
            for value in keys[pos + 1:]:
                b = int(value)
                if (a >> n) != (b >> n):
                    break
                yield a & mask, b & mask


def same_autocorrelation(a: int, b: int, n: int) -> bool:
    # At lag d the autocorrelation equals n-d minus twice the Hamming distance.
    for d in range(1, n):
        mask = (1 << (n - d)) - 1
        left = ((a ^ (a >> d)) & mask).bit_count()
        right = ((b ^ (b >> d)) & mask).bit_count()
        if left != right:
            return False
    return True


def word(bits: int, n: int) -> Word:
    return tuple(-1 if (bits >> j) & 1 else 1 for j in range(n))


def scan(n: int) -> tuple[int, int, int, int, int]:
    if n == 1:
        return 1, 0, 0, 0, 0
    representatives = candidates = same_ac = same_fourth = same_full = 0
    for last in range(2):
        keys = sorted_keys(n, last)
        representatives += len(keys)
        for a, b in tied_pairs(keys, n):
            candidates += 1
            if not same_autocorrelation(a, b, n):
                continue
            same_ac += 1
            x, y = word(a, n), word(b, n)
            # Equal autocorrelation implies equal variance. The fourth raw
            # moments now agree exactly when the fourth cumulants agree.
            if even_moments(x, 2)[2] != even_moments(y, 2)[2]:
                continue
            same_fourth += 1
            check(response(x) == response(y),
                  f"fourth order agrees but full responses differ at n={n}, {a=}, {b=}")
            same_full += 1
        del keys
    # Reversal followed by normalization fixes 2^floor(n/2) normalized
    # words. The remaining words pair up under this involution.
    expected = ((1 << (n - 1)) + (1 << (n // 2))) // 2
    check(representatives == expected, f"incorrect representative count at n={n}")
    return representatives, candidates, same_ac, same_fourth, same_full


if __name__ == "__main__":
    print("n representatives candidates same_autocorrelation same_fourth same_full")
    rows = []
    for length in range(1, 28):
        counts = scan(length)
        rows.append(counts)
        print(length, *counts, flush=True)
    totals = tuple(map(sum, zip(*rows)))
    print("total", *totals)
    check(totals[1:] == (21707, 1001, 563, 563), "unexpected totals")
