#!/usr/bin/env python3
"""Exact check of the order-117 matrix. Standard library only, about two seconds.

    python verify_d117.py

Computes the determinant twice with exact integers, by two unrelated methods, and compares it with the
previous record: fraction-free (Bareiss) elimination, and elimination modulo several primes put back
together with the Chinese remainder theorem.
"""

from pathlib import Path

N = 117
UNIT = 29 ** 57 * 2 ** 116
PREVIOUS, CLAIMED = 339 * UNIT, 341 * UNIT
FILE = Path(__file__).parent / "certificates/hadamard-maxdet/hadamard-maxdet-117-lower-341x29pow57x2pow116.yml"


def read_matrix():
    rows = [line.strip() for line in FILE.read_text().splitlines() if line.startswith("    ")]
    if len(rows) != N or any(len(r) != N or set(r) - {"+", "-"} for r in rows):
        raise SystemExit("not a %d x %d matrix of + and -" % (N, N))
    return [[1 if c == "+" else -1 for c in r] for r in rows]


def bareiss(m):
    a, prev, sign = [r[:] for r in m], 1, 1
    for k in range(N - 1):
        p = next((i for i in range(k, N) if a[i][k]), None)
        if p is None:
            return 0
        if p != k:
            a[k], a[p], sign = a[p], a[k], -sign
        for i in range(k + 1, N):
            for j in range(k + 1, N):
                q, r = divmod(a[i][j] * a[k][k] - a[i][k] * a[k][j], prev)
                assert r == 0
                a[i][j] = q
        prev = a[k][k]
    return abs(a[-1][-1])


def modular(m):
    # 16 primes just below 2**61 give far more than twice Hadamard's bound 117**58.5
    primes, p = [], 2 ** 61 - 1
    while len(primes) < 16:
        d, s = p - 1, 0
        while d % 2 == 0:
            d, s = d // 2, s + 1
        if all(pow(b, d, p) == 1 or any(pow(b, d << e, p) == p - 1 for e in range(s)) for b in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)):
            primes.append(p)
        p -= 2
    x, mod = 0, 1
    for p in primes:
        a, det = [[v % p for v in r] for r in m], 1
        for k in range(N):
            j = next((i for i in range(k, N) if a[i][k]), None)
            if j is None:
                det = 0
                break
            if j != k:
                a[k], a[j], det = a[j], a[k], -det
            det = det * a[k][k] % p
            inv = pow(a[k][k], -1, p)
            for i in range(k + 1, N):
                c = a[i][k] * inv % p
                a[i] = [(u - c * v) % p for u, v in zip(a[i], a[k])]
        x, mod = x + mod * ((det - x) * pow(mod, -1, p) % p), mod * p
    assert mod ** 2 > 4 * N ** N
    return min(x, mod - x)


matrix = read_matrix()
one, two = bareiss(matrix), modular(matrix)
print("|det| =", one)
print("Bareiss and modular agree:   ", one == two)
print("equals 341 * 29^57 * 2^116:  ", one == CLAIMED)
print("above the record of 339:     ", one > PREVIOUS, "(+%.4f%%)" % (100 * (one - PREVIOUS) / PREVIOUS))
raise SystemExit(0 if one == two == CLAIMED > PREVIOUS else 1)
