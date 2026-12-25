"""Exact check of a +-1 matrix against a determinant record. Standard library only, integers only.

usage: python verify.py matrix.txt [record_integer]
matrix.txt: n lines of n characters '+' and '-'. Exit code 0 only if |det| > record.
"""
import sys
from fractions import Fraction


def load(path):
    rows = [l.strip() for l in open(path, encoding="utf-8") if l.strip() and set(l.strip()) <= set("+-")]
    n = len(rows)
    assert n > 0 and all(len(r) == n for r in rows), "matrix is not square"
    return [[1 if c == "+" else -1 for c in r] for r in rows]


def det_bareiss(m):
    a, n, prev, sign = [r[:] for r in m], len(m), 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            piv = next((i for i in range(k + 1, n) if a[i][k]), None)
            if piv is None:
                return 0
            a[k], a[piv], sign = a[piv], a[k], -sign
        akk, rk = a[k][k], a[k]
        for i in range(k + 1, n):
            ri, aik = a[i], a[i][k]
            for j in range(k + 1, n):
                q, r = divmod(ri[j] * akk - aik * rk[j], prev)
                assert r == 0
                ri[j] = q
        prev = akk
    return sign * a[-1][-1]


def det_mod(m, p):
    a, n, d = [[x % p for x in r] for r in m], len(m), 1
    for k in range(n):
        piv = next((i for i in range(k, n) if a[i][k]), None)
        if piv is None:
            return 0
        if piv != k:
            a[k], a[piv], d = a[piv], a[k], -d
        d = d * a[k][k] % p
        inv = pow(a[k][k], -1, p)
        for i in range(k + 1, n):
            f = a[i][k] * inv % p
            if f:
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[k])]
    return d % p


def ehlich_squared(n):
    """Exact square of Ehlich's bound for n = 3 mod 4, maximised over the number of blocks."""
    best = Fraction(0)
    for s in range(1, n + 1):
        r = n // s
        v = n - r * s
        u = s - v
        q = 1 - Fraction(u * r, n - 3 + 4 * r) - Fraction(v * (r + 1), n + 1 + 4 * r)
        if q > 0:
            best = max(best, q * (n - 3) ** (n - s) * (n - 3 + 4 * r) ** u * (n + 1 + 4 * r) ** v)
    return best


def bound_squared(n):
    """Square of the classical upper bound for every residue class of n mod 4."""
    if n % 4 == 0: return Fraction(n) ** n
    if n % 4 == 1: return Fraction(2 * n - 1) * (n - 1) ** (n - 1)
    if n % 4 == 2: return Fraction(2 * n - 2) ** 2 * (n - 2) ** (n - 2)
    return ehlich_squared(n)


def main():
    m = load(sys.argv[1])
    n = len(m)
    d = det_bareiss(m)
    for p in (2**31 - 1, 2**61 - 1):
        assert det_mod(m, p) == d % p, "modular cross-check failed"
    d = abs(d)
    assert d % 2 ** (n - 1) == 0
    print(f"n = {n}\n|det| = {d}\n|det| / 2^{n-1} = {d // 2**(n-1)}")
    assert d * d <= bound_squared(n), "exceeds a proven upper bound: something is wrong"
    print("below the proven upper bound (Hadamard / Barba / Ehlich-Wojtas / Ehlich): yes")
    if len(sys.argv) > 2:
        rec = int(sys.argv[2])
        print(f"record = {rec}\nstrictly greater than record: {d > rec}")
        if d <= rec:
            sys.exit(1)


if __name__ == "__main__":
    main()
