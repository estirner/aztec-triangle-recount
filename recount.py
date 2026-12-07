#!/usr/bin/env python3
"""Recount domino tilings of Di Francesco's Aztec triangles from nothing.

Conjecture 1.4 of P. Di Francesco, "Twenty vertex model and domino tilings of the
Aztec triangle", Electron. J. Combin. 28(4) (2021) P4.38, arXiv:2102.02920, says that
the number Z_n of domino tilings of the Aztec triangle T_n (which equals the number of
20V DWBC3 configurations on the quadrangle Q_n, by Theorem 1.3 of the same paper) is

    Z_n = 2^(n(n-1)/2) * prod_{i=0}^{n-1} (4i+2)! / (n+2i+1)!  = 1, 4, 60, 3328, 678912, ...

This script uses only the Python standard library. It builds T_n cell by cell and
counts its domino tilings in two independent ways:

  A. a row-by-row transfer count over the cells of T_n (exact integers);
  B. the absolute value of a Kasteleyn determinant of T_n (exact integers, Bareiss).

As a third, separate check it evaluates Di Francesco's own Lindstrom-Gessel-Viennot
determinant (his Theorem 1.2 = Theorem 3.4, with the generating function of his
Theorem 3.3; the transpose of his [u^i v^j] matrix, so the same determinant):

  C. det_{0<=i,j<=n-1} [v^i u^j] (1+u) / (1 - v - 4uv - u^2 v + u^2 v^2).

It compares all of them with the product formula and stops with an error on any
mismatch.

The region (Byun and Ciucu, arXiv:2508.04545, Section 1 and Figure 1): T_n is the top
half of the Aztec diamond of order n-1 placed right-justified on top of the upper-left
half of the 2n x 2n square cut along its diagonal by a zigzag with steps of length two.
In rows from the top, with columns 0..2n-2:
  rows k = 1..n-1:            2k cells, columns n-k .. n+k-1   (half Aztec diamond)
  then for m = n-1 down to 0: two rows of 2m+1 cells, columns 0 .. 2m   (half square)
For n = 5 the row widths are 2,4,6,8, 9,9,7,7,5,5,3,3,1,1 (70 cells), as in their Figure 1.
"""
import argparse
import sys
from fractions import Fraction
from math import factorial


def region(n):
    """Cells (row, col) of the Aztec triangle T_n; row 0 is the top row."""
    cells = set()
    r = 0
    for k in range(1, n):
        for c in range(n - k, n + k):
            cells.add((r, c))
        r += 1
    for m in range(n - 1, -1, -1):
        for _ in range(2):
            for c in range(0, 2 * m + 1):
                cells.add((r, c))
            r += 1
    return cells


def product_formula(n):
    q = Fraction(2 ** (n * (n - 1) // 2))
    for i in range(n):
        q *= Fraction(factorial(4 * i + 2), factorial(n + 2 * i + 1))
    if q.denominator != 1:
        raise AssertionError("product formula is not an integer at n=%d" % n)
    return q.numerator


def count_transfer(cells):
    """Method A: domino tilings by a row-by-row transfer count.

    The state is the set of columns of the current row that are already covered by
    vertical dominoes coming down from the row above.
    """
    if not cells:
        return 1
    rows = sorted({r for r, _ in cells})
    width = max(c for _, c in cells) + 1
    states = {0: 1}
    for r in rows:
        here = [((r, c) in cells) for c in range(width)]
        below = [((r + 1, c) in cells) for c in range(width)]
        new = {}

        def fill(c, mask, nxt, ways):
            if c == width:
                new[nxt] = new.get(nxt, 0) + ways
                return
            bit = 1 << c
            if not here[c]:
                if mask & bit:
                    return  # a vertical domino would hang into a cell outside T_n
                fill(c + 1, mask, nxt, ways)
                return
            if mask & bit:
                fill(c + 1, mask, nxt, ways)  # already covered from above
                return
            # horizontal domino on (r,c),(r,c+1)
            if c + 1 < width and here[c + 1] and not (mask & (bit << 1)):
                fill(c + 2, mask, nxt, ways)
            # vertical domino on (r,c),(r+1,c)
            if below[c]:
                fill(c + 1, mask, nxt | bit, ways)

        for mask, ways in states.items():
            fill(0, mask, 0, ways)
        states = new
    return states.get(0, 0)


def bareiss_det(a):
    """Exact determinant of a square integer matrix (fraction-free elimination)."""
    a = [row[:] for row in a]
    size = len(a)
    if size == 0:
        return 1
    sign = 1
    prev = 1
    for k in range(size - 1):
        if a[k][k] == 0:
            for i in range(k + 1, size):
                if a[i][k] != 0:
                    a[k], a[i] = a[i], a[k]
                    sign = -sign
                    break
            else:
                return 0
        akk = a[k][k]
        rowk = a[k]
        for i in range(k + 1, size):
            rowi = a[i]
            aik = rowi[k]
            for j in range(k + 1, size):
                rowi[j] = (rowi[j] * akk - aik * rowk[j]) // prev
            rowi[k] = 0
        prev = akk
    return sign * a[size - 1][size - 1]


def count_kasteleyn(cells):
    """Method B: |det K| for a Kasteleyn signing of the cell-adjacency graph of T_n.

    Horizontal adjacencies get weight +1. The vertical adjacency between (r,c) and
    (r+1,c) gets weight (-1)^c, so every unit square face of the dual graph has exactly
    one edge of weight -1. T_n is simply connected, so every bounded face is such a
    square and |det K| is the number of perfect matchings (Kasteleyn).
    """
    black = sorted(p for p in cells if (p[0] + p[1]) % 2 == 0)
    white = sorted(p for p in cells if (p[0] + p[1]) % 2 == 1)
    if len(black) != len(white):
        return 0
    windex = {p: j for j, p in enumerate(white)}
    k = [[0] * len(white) for _ in black]
    for i, (r, c) in enumerate(black):
        for (rr, cc) in ((r, c - 1), (r, c + 1)):
            if (rr, cc) in windex:
                k[i][windex[(rr, cc)]] = 1
        for (rr, cc) in ((r - 1, c), (r + 1, c)):
            if (rr, cc) in windex:
                k[i][windex[(rr, cc)]] = -1 if c % 2 else 1
    return abs(bareiss_det(k))


def lgv_matrix(n):
    """M[i][j] = [v^i u^j] (1+u)/(1 - v - 4uv - u^2 v + u^2 v^2), Di Francesco Thm 3.3."""
    f = [[0] * n for _ in range(n)]
    for a in range(n):          # power of v
        for b in range(n):      # power of u
            val = 0
            if a == 0 and b in (0, 1):
                val += 1
            if a >= 1:
                val += f[a - 1][b]
                if b >= 1:
                    val += 4 * f[a - 1][b - 1]
                if b >= 2:
                    val += f[a - 1][b - 2]
            if a >= 2 and b >= 2:
                val -= f[a - 2][b - 2]
            f[a][b] = val
    return f


def count_lgv(n):
    """Method C: Di Francesco's determinant (his Theorem 1.2 = 3.4; entries from Thm 3.3)."""
    return bareiss_det(lgv_matrix(n))


def self_test():
    """Check methods A and B on regions whose tiling counts are classical."""
    def rect(h, w):
        return {(r, c) for r in range(h) for c in range(w)}

    def aztec_diamond(k):
        cells = set()
        for r in range(2 * k):
            half = r + 1 if r < k else 2 * k - r
            for c in range(k - half, k + half):
                cells.add((r, c))
        return cells

    fib = [1, 1]
    while len(fib) < 12:
        fib.append(fib[-1] + fib[-2])
    cases = [("2x%d rectangle" % w, rect(2, w), fib[w]) for w in range(1, 11)]
    cases += [("8x8 board", rect(8, 8), 12988816),         # Kasteleyn; Temperley-Fisher
              ("3x4 rectangle", rect(3, 4), 11),
              ("3x3 rectangle", rect(3, 3), 0)]
    cases += [("Aztec diamond of order %d" % k, aztec_diamond(k), 2 ** (k * (k + 1) // 2))
              for k in range(1, 7)]                      # Elkies-Kuperberg-Larsen-Propp
    # a 4x4 board with its central 2x2 block removed: the 12-cell ring has 2 tilings;
    # it is not simply connected, so only the transfer count is expected to match
    ring = rect(4, 4) - {(1, 1), (1, 2), (2, 1), (2, 2)}
    for name, cells, want in cases:
        a = count_transfer(cells)
        b = count_kasteleyn(cells)
        if a != want or b != want:
            raise AssertionError("self-test %s: transfer %d, Kasteleyn %d, expected %d"
                                 % (name, a, b, want))
    if count_transfer(ring) != 2:
        raise AssertionError("self-test ring: transfer count %d, expected 2"
                             % count_transfer(ring))
    print("Self-test passed: %d classical regions (rectangles, 8x8 board, Aztec diamonds) "
          "and a ring.\n" % len(cases))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--transfer-max", type=int, default=11,
                    help="largest n for method A (default 11)")
    ap.add_argument("--kasteleyn-max", type=int, default=16,
                    help="largest n for method B (default 16)")
    ap.add_argument("--lgv-max", type=int, default=40,
                    help="largest n for method C (default 40)")
    args = ap.parse_args()

    self_test()
    published = [1, 4, 60, 3328, 678912]  # Di Francesco, abstract and Conjecture 1.4
    nmax = max(args.transfer_max, args.kasteleyn_max, args.lgv_max)
    bad = 0
    print("| n | cells | product formula | A transfer | B Kasteleyn | C LGV det |")
    print("|---|---|---|---|---|---|")
    for n in range(1, nmax + 1):
        cells = region(n)
        if len(cells) != 3 * n * n - n:
            raise AssertionError("T_%d has %d cells, expected 3n^2-n" % (n, len(cells)))
        z = product_formula(n)
        cols = []
        for limit, fn, arg in ((args.transfer_max, count_transfer, cells),
                               (args.kasteleyn_max, count_kasteleyn, cells),
                               (args.lgv_max, count_lgv, n)):
            if n <= limit:
                v = fn(arg)
                if v != z:
                    bad += 1
                    cols.append("%d MISMATCH" % v)
                else:
                    cols.append("=")
            else:
                cols.append("-")
        if n <= len(published) and published[n - 1] != z:
            bad += 1
            cols[0] += " (differs from published %d)" % published[n - 1]
        zs = str(z)
        if len(zs) > 40:
            zs = "%s...%s (%d digits)" % (zs[:12], zs[-12:], len(zs))
        print("| %d | %d | %s | %s |" % (n, len(cells), zs, " | ".join(cols)))
        sys.stdout.flush()
    if bad:
        print("\n%d mismatches" % bad)
        sys.exit(1)
    print("\nAll counts equal the product formula ('=' means equal, '-' means not run).")


if __name__ == "__main__":
    main()
