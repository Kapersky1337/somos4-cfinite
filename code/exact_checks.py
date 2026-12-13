"""Exact (rational-arithmetic) checks for the paper Patel-Somos4-Rowland-question.pdf.  No floating point.

Run:  python3 exact_checks.py
"""
from fractions import Fraction as Fr


def somos(N):
    s = [1, 1, 1, 1]
    for n in range(4, N + 1):
        num = s[n - 1] * s[n - 3] + s[n - 2] ** 2
        q, r = divmod(num, s[n - 4])
        assert r == 0, 'non-integer term'
        s.append(q)
    return s


# Curve E: Y^2 = 4x^3 - g2 x - g3 with g2 = 4, g3 = -1, i.e. Y^2 = 4x^3 - 4x + 1
# (from y^2 + y = x^3 - x via Y = 2y + 1).  Group law in these coordinates.
O = None


def on_curve(P):
    x, Y = P
    return Y * Y == 4 * x ** 3 - 4 * x + 1


def add(P, Q):
    if P is O:
        return Q
    if Q is O:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and y1 == -y2:
        return O
    if P == Q:
        lam = (12 * x1 * x1 - 4) / (2 * y1)       # dY/dx = (12x^2 - 4)/(2Y)
    else:
        lam = (y2 - y1) / (x2 - x1)
    # Y^2 = 4x^3 + ...: x3 = lam^2/4 - x1 - x2
    x3 = lam * lam / 4 - x1 - x2
    y3 = lam * (x1 - x3) - y1
    return (x3, y3)


def mul(k, P):
    R = O
    for _ in range(k):
        R = add(R, P)
    return R


def main():
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(('PASS ' if cond else 'FAIL ') + name)

    s = somos(400)
    # somos() builds s(n) as Python ints by integer division; checking the recurrence exactly on these
    # ints shows that the rational recurrence produces exactly these integers (an inexact division fails here).
    check('Somos-4 integral for n <= 400 (A006720 indexing s(0..3)=1)',
          all(s[n] * s[n - 4] == s[n - 1] * s[n - 3] + s[n - 2] ** 2 for n in range(4, 401)))
    check('s(n) > s(n-1) for 4 <= n <= 400', all(s[n] > s[n - 1] for n in range(4, 401)))
    check('first terms match OEIS A006720', s[:20] == [1, 1, 1, 1, 2, 3, 7, 23, 59, 314, 1529, 8209, 83313, 620297,
                                                      7869898, 126742987, 1687054711, 47301104551, 1123424582771,
                                                      32606721084786])

    # literal reading: f = 1,1,1,1,2,3,4,... (f(N) = N-3 for N >= 4) is C-finite with char poly x^3 (x-1)^2
    def f(N):
        return 1 if N <= 4 else N - 3
    check('f(N) = 2 f(N-1) - f(N-2) for 6 <= N < 10^4 (order-5 recurrence, char poly x^5-2x^4+x^3)',
          all(f(N) == 2 * f(N - 1) - f(N - 2) for N in range(6, 10 ** 4)))
    a = [None] + s  # Zeilberger indexing a(1..4) = 1
    places = [None, 1, 2, 3] + [a[n] + 3 for n in range(4, 30)]
    check('a(n) = f(place(n)) for 1 <= n < 30 with strictly increasing places',
          all(f(places[n]) == a[n] for n in range(1, 30)) and all(places[n] < places[n + 1] for n in range(1, 29)))
    # the same with c_d != 0: g(N) = 1 (N even), (N-5)/2 (N odd), char poly (x^2-1)^2
    def g(N):
        return 1 if N % 2 == 0 else (N - 5) // 2
    check('g(N) = 2 g(N-2) - g(N-4) for 5 <= N < 10^4 (char poly (x^2-1)^2, so c_4 = -1)',
          all(g(N) == 2 * g(N - 2) - g(N - 4) for N in range(5, 10 ** 4)))
    places2 = [None, 2, 4, 6, 8] + [2 * a[n] + 5 for n in range(5, 30)]
    check('a(n) = g(place(n)) for 1 <= n < 30 with strictly increasing places',
          all(g(places2[n]) == a[n] for n in range(1, 30)) and all(places2[n] < places2[n + 1] for n in range(1, 29)))

    P = (Fr(0), Fr(1))
    check('P = (0,1) on Y^2 = 4x^3 - 4x + 1', on_curve(P))
    mults = {}
    for k in range(1, 13):
        Q = mul(k, P)
        mults[k] = Q
        check(f'{k}P on curve', Q is not O and on_curve(Q))
    print('  multiples:', {k: (str(v[0]), str(v[1])) for k, v in mults.items() if k <= 6})
    check('x(2P) = 1', mults[2][0] == 1)
    check('x(3P) = -1', mults[3][0] == -1)
    check('x(4P) = 2', mults[4][0] == 2)
    check("Y(P) = p'(u) = 1", P[1] == 1)

    # division values psi_k(u) = sigma(ku)/sigma(u)^{k^2} from psi_{k+1} psi_{k-1} = psi_k^2 (p(u) - p(ku)),
    # psi_1 = 1, psi_2 = -p'(u) = -1 (DLMF 23.10.10), p(u) = x(P) = 0
    psi = {1: Fr(1), 2: Fr(-1)}
    for k in range(2, 12):
        psi[k + 1] = psi[k] ** 2 * (P[0] - mults[k][0]) / psi[k - 1]
    print('  psi_1..psi_12 =', [str(psi[k]) for k in range(1, 13)])
    check('psi_3 = psi_4 = -1 (so psi_2^2 = psi_4^2 = 1)', psi[3] == -1 and psi[4] == -1)
    # A006769 (EDS of y^2+y=x^3-x at (0,0)): 0, 1, 1, -1, 1, 2, -1, -3, -5, 7, -4, -23, 29
    # sigma-normalised values differ from the algebraic division values (A006769) by (-1)^(k-1):
    # sigma(2z)/sigma(z)^4 = -p'(z) = -Y, while the algebraic psi_2 = 2y+1 = Y.  Equal for odd k.
    A006769 = [1, 1, -1, 1, 2, -1, -3, -5, 7, -4, -23, 29]
    check('psi_k = (-1)^(k-1) A006769(k) for k <= 12 (equal for odd k)',
          [psi[k] for k in range(1, 13)] == [(-1) ** (k - 1) * A006769[k - 1] for k in range(1, 13)])
    # Somos-4 = (-1)^n psi_{2n-3} for n with 2n-3 >= 1 (and psi_{-m} = -psi_m)
    ps = lambda m: psi[m] if m > 0 else -psi[-m]
    check('s(n) = (-1)^n psi_{2n-3}(u) for 0 <= n <= 7', all(s[n] == (-1) ** n * ps(2 * n - 3) for n in range(0, 8)))

    # Non-torsion of P via Nagell-Lutz on the integral model Y'^2 = X^3 - 16 X + 16 (X = 4x, Y' = 4Y)
    a4, a6 = -16, 16
    disc_part = 4 * a4 ** 3 + 27 * a6 ** 2
    X4, Y4 = 4 * mults[4][0], 4 * mults[4][1]
    check('4P = (8, -20) on Y\'^2 = X^3 - 16X + 16', (X4, Y4) == (8, -20) and Y4 ** 2 == X4 ** 3 + a4 * X4 + a6)
    check(f'Nagell-Lutz: Y(4P)^2 = 400 does not divide 4a^3+27b^2 = {disc_part}, so 4P (hence P) has infinite order',
          disc_part % (Y4 * Y4) != 0)
    # Somos symmetric relation used for D > 0 (telescoping): s(n)s(n-4)/(s(n-1)s(n-3)) = 1 + s(n-2)^2/(s(n-1)s(n-3))
    check('recurrence identity rechecked n <= 400', all(s[n] * s[n - 4] == s[n - 1] * s[n - 3] + s[n - 2] ** 2 for n in range(4, 401)))

    # Two-sided Somos-4 (Section 1, Corollary 4.5): run the recurrence backwards,
    # s(n-4) = (s(n-1)s(n-3) + s(n-2)^2)/s(n), and compare with s(3-n).
    two = {n: s[n] for n in range(0, 401)}
    for n in range(3, -397, -1):
        q, r = divmod(two[n - 1] * two[n - 3] + two[n - 2] ** 2, two[n])
        assert r == 0, 'non-integer backward term'
        two[n - 4] = q
    check('two-sided extension by the backward recurrence: s(n) = s(3-n) for -397 <= n <= -1',
          all(two[n] == two[3 - n] for n in range(-397, 0)))
    check('two-sided sequence is positive and satisfies the recurrence at every index -396 <= n <= 400',
          all(v > 0 for v in two.values()) and
          all(two[n] * two[n - 4] == two[n - 1] * two[n - 3] + two[n - 2] ** 2 for n in range(-396, 401)))

    # Remark 4.7: consecutive terms are coprime, and x((2n-3)P) = (s(n)^2 - s(n-1)s(n+1))/s(n)^2 in lowest
    # terms, so s(n) = z_{2n-3} where x(kP) = x_k/z_k^2 (x is the same on E and on y^2+y=x^3-x).
    from math import gcd, isqrt
    check('gcd(s(n), s(n+1)) = 1 for 0 <= n < 400', all(gcd(s[n], s[n + 1]) == 1 for n in range(0, 400)))
    NZ = 100
    xk = {}
    R = O
    for k in range(1, 2 * NZ - 2):  # k = 1, ..., 2NZ-3
        R = add(R, P)
        assert on_curve(R)
        xk[k] = R[0]

    def sqden(x):
        d = x.denominator
        r = isqrt(d)
        assert r * r == d, 'denominator not a square'
        return r

    z = {k: sqden(xk[k]) for k in xk}
    check(f'x((2n-3)P) = (s(n)^2 - s(n-1)s(n+1))/s(n)^2 and z_(2n-3) = s(n) for 2 <= n <= {NZ}',
          all(xk[2 * n - 3] == Fr(s[n] ** 2 - s[n - 1] * s[n + 1], s[n] ** 2) and z[2 * n - 3] == s[n]
              for n in range(2, NZ + 1)))
    # Short model Y'^2 = X^3 - 16X + 16, X = 4x (the form y^2 = x^3 + Ax + B of Luca and Ward): its denominators
    # are z_k/2 if 5 | k and z_k otherwise (good reduction at 2, P has order 5 in E(F_2)).
    check(f'short model X = 4x: denominator z_k/2 if 5 | k, else z_k; 2 | z_k iff 5 | k (1 <= k <= {2 * NZ - 3})',
          all(sqden(4 * xk[k]) == (z[k] // 2 if k % 5 == 0 else z[k]) and (z[k] % 2 == 0) == (k % 5 == 0)
              for k in xk))
    print('ALL EXACT CHECKS', 'PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
