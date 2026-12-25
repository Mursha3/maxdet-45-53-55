"""Second, independent check of the three matrices. Shares no code with verify.py.

For each matrix: shape and entries; |det| by Gaussian elimination over the rationals, by elimination modulo six
primes below 2^61 combined with the Chinese remainder theorem, and (if SymPy is installed) by SymPy's Bareiss routine;
divisibility by 2^(n-1); comparison with the stated value and with the previous record; the upper bound B(n) and the
ratios |det| / B(n), printed truncated to 12 digits; the sharper upper bounds known for n = 45 and 53.

usage: python check_independent.py        (run from the folder that contains the matrix files)
"""
import math
from fractions import Fraction

try:
    import sympy
except ImportError:
    sympy = None

STATED = {45: 11803187987795941461612556860247769088,
          53: 3407712941989039889022618263803131346565464064,
          55: 410186270246002225336426103593500672000000000000}
PREVIOUS = {45: 89 * 11**21 * 2**44,
            53: 105 * 13**25 * 2**52,
            55: 406626375128386037259596346985070127990859366400}


def load(path):
    rows = [l.strip() for l in open(path, encoding="utf-8") if l.strip()]
    n = len(rows)
    assert all(len(r) == n for r in rows), "not square"
    assert set("".join(rows)) <= set("+-"), "entries other than + and -"
    return [[1 if c == "+" else -1 for c in r] for r in rows]


def det_rational(A):
    M = [[Fraction(x) for x in r] for r in A]
    n, d = len(M), Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv], d = M[piv], M[c], -d
        d *= M[c][c]
        for r in range(c + 1, n):
            if M[r][c] != 0:
                q = M[r][c] / M[c][c]
                M[r] = [a - q * b for a, b in zip(M[r], M[c])]
    assert d.denominator == 1
    return int(d)


def is_prime(x):
    if x < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if x % p == 0:
            return x == p
    d, s = x - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        y = pow(a, d, x)
        if y in (1, x - 1):
            continue
        for _ in range(s - 1):
            y = y * y % x
            if y == x - 1:
                break
        else:
            return False
    return True


def det_mod(A, p):
    M = [[x % p for x in r] for r in A]
    n, d = len(M), 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv], d = M[piv], M[c], -d
        d = d * M[c][c] % p
        inv = pow(M[c][c], p - 2, p)
        for r in range(c + 1, n):
            if M[r][c]:
                q = M[r][c] * inv % p
                M[r] = [(a - q * b) % p for a, b in zip(M[r], M[c])]
    return d % p


def det_crt(A):
    primes, x = [], (1 << 61) - 1
    while len(primes) < 6:
        if is_prime(x):
            primes.append(x)
        x -= 2
    P, r = 1, 0
    for p in primes:
        t = (det_mod(A, p) - r) * pow(P, -1, p) % p
        r, P = r + P * t, P * p
    n = len(A)
    assert P > 2 * math.isqrt(n**n) + 2, "the primes do not cover Hadamard's bound"
    return r - P if r > P // 2 else r


def bound_squared(n):
    """Barba's bound for n = 1 (mod 4); Ehlich's bound for n = 3 (mod 4), maximised over s = 2..n."""
    if n % 4 == 1:
        return Fraction((2 * n - 1) * (n - 1) ** (n - 1)), "Barba"
    best, arg = Fraction(0), None
    for s in range(2, n + 1):
        r, v = divmod(n, s)
        u = s - v
        q = 1 - Fraction(u * r, n - 3 + 4 * r) - Fraction(v * (r + 1), n + 1 + 4 * r)
        if q > 0:
            g = q * (n - 3) ** (n - s) * (n - 3 + 4 * r) ** u * (n + 1 + 4 * r) ** v
            if g > best:
                best, arg = g, s
    return best, f"Ehlich, maximum at s = {arg}"


def truncated_ratio(d, b2, digits=12):
    """floor(10^digits * d / sqrt(b2)) / 10^digits, exactly."""
    q = Fraction(d * d * 10 ** (2 * digits)) / b2
    k = math.isqrt(q.numerator // q.denominator)
    return f"0.{k:0{digits}d}" if k < 10**digits else str(Fraction(k, 10**digits))


def main():
    for n in (45, 53, 55):
        A = load(f"maxdet_{n}.txt")
        assert len(A) == n
        d1, d2 = abs(det_rational(A)), abs(det_crt(A))
        d3 = abs(int(sympy.Matrix(A).det(method="bareiss"))) if sympy else None
        agree = d1 == d2 and (d3 is None or d3 == d1)
        print(f"n = {n}: |det| = {d1}")
        print(f"  rational elimination, CRT{', SymPy' if sympy else ''} agree: {agree}" + ("" if sympy else " (SymPy not installed, skipped)"))
        print(f"  equals the stated value: {d1 == STATED[n]}; divisible by 2^{n - 1}: {d1 % 2 ** (n - 1) == 0}")
        b2, name = bound_squared(n)
        print(f"  bound: {name}; |det| < B({n}): {d1 * d1 < b2}")
        print(f"  ratio |det| / B({n}): previous {truncated_ratio(PREVIOUS[n], b2)}, new {truncated_ratio(d1, b2)} (truncated)")
        g = Fraction(d1, PREVIOUS[n]) - 1
        print(f"  greater than the previous record {PREVIOUS[n]}: {d1 > PREVIOUS[n]}; gain {math.floor(g * 10**6) / 10**4:.4f} % (truncated)")
        assert agree and d1 == STATED[n] and d1 % 2 ** (n - 1) == 0 and d1 * d1 < b2 and d1 > PREVIOUS[n]
    sharper = {45: 99 * 11**21 * 2**44, 53: 129 * 13**25 * 2**52}  # upper bounds listed by Leaps in Bounds, attributed to Brent, Orrick, Osborn, Zimmermann (2011)
    for n, u in sharper.items():
        print(f"  n = {n}: |det| < {u} (sharper upper bound): {STATED[n] < u}")
        assert STATED[n] < u
    assert bound_squared(55)[0] == 4 * 769 * 52**49 * 88**4
    assert Fraction(PREVIOUS[45] ** 2) / bound_squared(45)[0] == Fraction(89, 121)
    assert Fraction(PREVIOUS[53] ** 2) / bound_squared(53)[0] == Fraction(105, 169)
    print("B(55)^2 = 4 * 769 * 52^49 * 88^4; previous ratios for 45 and 53 are sqrt(89)/11 and sqrt(105)/13: confirmed")
    print("all checks passed")


if __name__ == "__main__":
    main()
