#!/usr/bin/env python3
"""Rebuilds the record matrix from four lines of 29 signs. Standard library only, instant.

    python build_d117.py            compares the result with the certificate
    python build_d117.py --print    writes the matrix

1. Goethals and Seidel (1970): four +1/-1 sequences whose periodic autocorrelations add up to zero give a
   Hadamard matrix H of order 4 x 29 = 116.
2. Orrick and Solomon (2003, Theorem 3.1): H and three of its rows give a matrix of order 117.
"""

import sys
from pathlib import Path

A = "+----++-+---++-+-+-+----++++-"
B = "++----+----+++-+-+-----+-++--"
C = "++++-++--++---+-++--+++++++--"
D = "+---+-------++-+-+-++-++-++-+"
THREE_ROWS = (29, 54, 96)
FILE = Path(__file__).parent / "certificates/hadamard-maxdet/hadamard-maxdet-117-lower-341x29pow57x2pow116.yml"

K, N = 29, 116
a, b, c, d = ([1 if ch == "+" else -1 for ch in s] for s in (A, B, C, D))


def hadamard():
    """Goethals-Seidel array. Each block is one sequence, shifted by one place from row to row."""
    circulant = lambda x, i, j: x[(j - i) % K]
    mirrored = lambda x, i, j: x[(-i - j) % K]
    flipped = lambda x, i, j: x[(i + j) % K]
    blocks = [
        [(1, a, circulant), (1, b, mirrored), (1, c, mirrored), (1, d, mirrored)],
        [(-1, b, mirrored), (1, a, circulant), (1, d, flipped), (-1, c, flipped)],
        [(-1, c, mirrored), (-1, d, flipped), (1, a, circulant), (1, b, flipped)],
        [(-1, d, mirrored), (1, c, flipped), (-1, b, flipped), (1, a, circulant)],
    ]
    return [[s * f(x, i % K, j % K) for j in range(N) for s, x, f in [blocks[i // K][j // K]]] for i in range(N)]


def extend(h):
    """113 rows of H, rescaled, plus one column and four new rows."""
    x, y, z = (h[i] for i in THREE_ROWS)
    product = [p * q * r for p, q, r in zip(x, y, z)]
    out = []
    for i, row in enumerate(h):
        if i not in THREE_ROWS:
            row = [u * p for u, p in zip(row, product)]
            sign = -1 if sum(row) < 0 else 1
            out.append([sign * u for u in row] + [-1])
    # every column has one of four types, given by the signs of the three rows; each new row marks one type
    kind = [(u * p, v * p) for u, v, p in zip(x, y, product)]
    for t in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        out.append([-1 if q == t else 1 for q in kind] + [1])
    return out


def main():
    h = hadamard()
    orthogonal = all(sum(u * v for u, v in zip(h[i], h[j])) == (N if i == j else 0) for i in range(N) for j in range(i + 1))
    matrix = ["".join("+" if u > 0 else "-" for u in row) for row in extend(h)]
    if "--print" in sys.argv:
        print("\n".join(matrix))
        return 0
    certificate = [line.strip() for line in FILE.read_text().splitlines() if line.startswith("    ")]
    print("the four lines give a Hadamard matrix of order 116: ", orthogonal)
    print("extended to order 117, it is the certificate matrix:", matrix == certificate)
    return 0 if orthogonal and matrix == certificate else 1


if __name__ == "__main__":
    raise SystemExit(main())
