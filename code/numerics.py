"""Numerical checks for the paper Patel-Somos4-Rowland-question.pdf (Somos-4 and C-finite sequences at polynomial places).

Run:  python3 numerics.py   (needs mpmath)
Everything printed is also written to numerics.log by the caller (tee).

Indexing: s(0)=s(1)=s(2)=s(3)=1, s(n)=(s(n-1)s(n-3)+s(n-2)^2)/s(n-4)  (OEIS A006720).
Zeilberger's a(n) (a(1..4)=1) is a(n) = s(n-1).
"""
import sys
from fractions import Fraction
import mpmath as mp


def somos(N):
    s = [1, 1, 1, 1]
    for n in range(4, N + 1):
        num = s[n - 1] * s[n - 3] + s[n - 2] ** 2
        q, r = divmod(num, s[n - 4])
        assert r == 0
        s.append(q)
    return s


def setup(dps):
    mp.mp.dps = dps
    g2, g3 = mp.mpf(4), mp.mpf(-1)
    # roots of 4x^3 - g2 x - g3 = 4x^3 - 4x + 1
    roots = sorted([mp.re(r) for r in mp.polyroots([4, 0, -4, 1], maxsteps=200, extraprec=4 * dps)], reverse=True)
    e1, e2, e3 = roots
    m = (e2 - e3) / (e1 - e3)
    K, Kp = mp.ellipk(m), mp.ellipk(1 - m)
    w1 = K / mp.sqrt(e1 - e3)                 # real half-period
    w3 = 1j * Kp / mp.sqrt(e1 - e3)           # imaginary half-period
    tau = w3 / w1
    q = mp.exp(1j * mp.pi * tau)              # nome, real in (0,1)
    q = mp.re(q)
    th1p = mp.jtheta(1, 0, q, 1)
    th1ppp = mp.jtheta(1, 0, q, 3)
    eta1 = -(mp.pi ** 2) / (12 * w1) * th1ppp / th1p
    eta3 = (eta1 * w3 - 1j * mp.pi / 2) / w1  # Legendre: eta1 w3 - eta3 w1 = i pi/2
    C = dict(g2=g2, g3=g3, e1=e1, e2=e2, e3=e3, w1=w1, w3=w3, tau=tau, q=q, th1p=th1p, eta1=eta1, eta3=eta3)

    def sigma(z):
        v = mp.pi * z / (2 * w1)
        return (2 * w1 / mp.pi) * mp.exp(eta1 * z ** 2 / (2 * w1)) * mp.jtheta(1, v, q) / th1p

    def wp(z):  # Weierstrass p via theta quotient (DLMF 23.6.2)
        v = mp.pi * z / (2 * w1)
        return e1 + (mp.pi * mp.jtheta(3, 0, q) * mp.jtheta(4, 0, q) * mp.jtheta(2, v, q) / (2 * w1 * mp.jtheta(1, v, q))) ** 2

    def wpd(z):
        return mp.diff(wp, z)

    C['sigma'], C['wp'], C['wpd'] = sigma, wp, wpd
    return C


def main():
    out = []

    def say(*a):
        line = ' '.join(str(x) for x in a)
        print(line)
        sys.stdout.flush()

    S = somos(400)
    say('Somos-4 s(0..12):', S[:13])
    # strictly increasing after the four 1s
    say('check: s(n) > s(n-1) for 4 <= n <= 400:', 'PASS' if all(S[n] > S[n - 1] for n in range(4, 401)) else 'FAIL')

    C = setup(60)
    g2, g3, e1, e2, e3 = C['g2'], C['g3'], C['e1'], C['e2'], C['e3']
    w1, w3, q, eta1, eta3 = C['w1'], C['w3'], C['q'], C['eta1'], C['eta3']
    sigma, wp, wpd = C['sigma'], C['wp'], C['wpd']
    say('e1,e2,e3 =', mp.nstr(e1, 20), mp.nstr(e2, 20), mp.nstr(e3, 20))
    say('omega1 =', mp.nstr(w1, 25), ' omega3 =', mp.nstr(w3, 25))
    say('nome q =', mp.nstr(q, 25), ' eta1 =', mp.nstr(eta1, 25), ' eta3 =', mp.nstr(eta3, 25))

    # sanity: sigma Taylor series sigma(z) = z - g2 z^5/240 - g3 z^7/840 + O(z^9)
    z = mp.mpf('0.01') + mp.mpf('0.003') * 1j
    taylor = z - g2 * z ** 5 / 240 - g3 * z ** 7 / 840
    say('sigma Taylor check |sigma(z)-taylor| (expect about g2^2 |z|^9/161280 = 1.5e-22):', mp.nstr(abs(sigma(z) - taylor), 5))
    # sanity: p'^2 = 4p^3 - g2 p - g3 at a random point
    z = mp.mpf('0.37') + mp.mpf('0.61') * 1j
    say('ODE check |p\'^2-(4p^3-g2 p-g3)|:', mp.nstr(abs(wpd(z) ** 2 - (4 * wp(z) ** 3 - g2 * wp(z) - g3)), 5))
    # sanity: p = -(log sigma)''
    lp = -mp.diff(lambda x: mp.log(sigma(x)), z, 2)
    say('check p = -(log sigma)\'\' :', mp.nstr(abs(lp - wp(z)), 5))
    # quasi-periodicity sigma(z+2w3) = -exp(2 eta3 (z+w3)) sigma(z) and sigma(z+2w1) = -exp(2 eta1 (z+w1)) sigma(z)
    say('quasi-periodicity w3 check:', mp.nstr(abs(sigma(z + 2 * w3) + mp.exp(2 * eta3 * (z + w3)) * sigma(z)), 5))
    say('quasi-periodicity w1 check:', mp.nstr(abs(sigma(z + 2 * w1) + mp.exp(2 * eta1 * (z + w1)) * sigma(z)), 5))
    # addition formula sigma(z+w)sigma(z-w) = sigma(z)^2 sigma(w)^2 (p(w)-p(z))
    w = mp.mpf('0.23') - mp.mpf('0.17') * 1j
    say('addition formula check:', mp.nstr(abs(sigma(z + w) * sigma(z - w) - sigma(z) ** 2 * sigma(w) ** 2 * (wp(w) - wp(z))), 5))
    say('duplication sigma(2z) = -p\'(z) sigma(z)^4 check:', mp.nstr(abs(sigma(2 * z) + wpd(z) * sigma(z) ** 4), 5))

    # elliptic logarithm of P=(0,1) on the egg: u = w3 + t, t real in (0, 2 w1)
    f = lambda t: mp.re(wp(w3 + t))
    t0 = mp.findroot(f, (mp.mpf('0.01'), w1 - mp.mpf('0.01')), solver='illinois')
    cands = [t0, 2 * w1 - t0]
    t = None
    for tc in cands:
        d = wpd(w3 + tc)
        say('  candidate t =', mp.nstr(tc, 25), ' p(u) =', mp.nstr(wp(w3 + tc), 5), " p'(u) =", mp.nstr(d, 20))
        if abs(d - 1) < mp.mpf(10) ** (-30):
            t = tc
    assert t is not None
    u = w3 + t
    say('u = w3 + t with t =', mp.nstr(t, 30))
    say("p(u) =", mp.nstr(wp(u), 5), " p'(u) =", mp.nstr(wpd(u), 30))
    # multiples: x(2P)=1, x(3P)=-1, x(4P)=2
    for k, xk in [(2, 1), (3, -1), (4, 2)]:
        say(f'p({k}u) =', mp.nstr(wp(k * u), 30), ' expected', xk)
    # division values psi_k = sigma(k u)/sigma(u)^(k^2)
    for k in range(1, 6):
        say(f'psi_{k}(u) =', mp.nstr(sigma(k * u) / sigma(u) ** (k * k), 30))
    theta = t / w1
    cfr, x = [], theta
    for _ in range(25):
        a = int(mp.floor(x)); cfr.append(a); x = 1 / (x - a)
    say('theta = t/omega1 =', mp.nstr(theta, 30), '  continued fraction (first 25):', cfr)

    # direct sigma formula:  s(n) = (-1)^n sigma((2n-3)u)/sigma(u)^((2n-3)^2) for all integers n
    # (two-sided Somos-4: s(n) = s(3-n) for n < 0)
    su = sigma(u)
    worst = mp.mpf(0)
    for n in range(-25, 26):
        sn = S[n] if n >= 0 else S[3 - n]
        val = (-1) ** n * sigma((2 * n - 3) * u) / su ** ((2 * n - 3) ** 2)
        rel = abs(val - sn) / sn
        worst = max(worst, rel)
    say('direct sigma formula, n=-25..25, max relative error:', mp.nstr(worst, 5))

    # reduced formula s(n) = Phi(n) * theta4(pi (2n-3) t /(2 w1)),
    # log Phi(n) = log[ 2(n-2)eta3((n-1)w3+y) + eta1 (w3+y)^2/(2 w1) - i pi y/(2 w1) ] + const - (2n-3)^2 log sigma(u), y=(2n-3)t
    const = mp.log((2 * w1 / (mp.pi * C['th1p'])) * 1j * q ** (-mp.mpf(1) / 4))
    lsu = mp.log(su)

    def logPhi(n):
        y = (2 * n - 3) * t
        return (2 * (n - 2) * eta3 * ((n - 1) * w3 + y) + eta1 * (w3 + y) ** 2 / (2 * w1)
                - 1j * mp.pi * y / (2 * w1) + const - (2 * n - 3) ** 2 * lsu)

    # quadratic coefficients of log Phi (a2 n^2 + a1 n + a0), obtained by finite differences (exact for a quadratic)
    L0, L1, L2 = logPhi(0), logPhi(1), logPhi(2)
    a2 = (L2 - 2 * L1 + L0) / 2
    a1 = L1 - L0 - a2
    a0 = L0
    say('log Phi(n) = a2 n^2 + a1 n + a0 with a2 =', mp.nstr(a2, 25), ' a1 =', mp.nstr(a1, 25), ' a0 =', mp.nstr(a0, 25))
    D = mp.re(a2)
    say('growth constant D = Re(a2) =', mp.nstr(D, 30), '  (OEIS: 0.10222281...)')
    # Hone's form: D = zeta(w1) kappa^2/(2 w1) - log|sigma(kappa)| with kappa = 2t reduced mod 2 w1
    kappa = mp.fmod(2 * t, 2 * w1)
    Dh = eta1 * kappa ** 2 / (2 * w1) - mp.log(abs(sigma(kappa)))
    say('Hone kappa = 2t mod 2w1 =', mp.nstr(kappa, 20), ' (OEIS k=1.859185431);  D_Hone =', mp.nstr(Dh, 30))

    worst = mp.mpf(0)
    imag_worst = mp.mpf(0)
    for n in range(-50, 401):
        mp.mp.dps = 60
        th4 = mp.jtheta(4, mp.pi * (2 * n - 3) * t / (2 * w1), q)
        lv = logPhi(n) + mp.log(th4)
        # compare log values (s(n) up to 10^7000; s(n) = s(3-n) for n < 0)
        ls = mp.log(S[n] if n >= 0 else S[3 - n])
        err = abs(mp.re(lv) - ls)
        worst = max(worst, err)
        # imaginary part of log Phi must be 0 mod 2 pi (Phi(n) > 0)
        im = mp.im(lv) / (2 * mp.pi)
        imag_worst = max(imag_worst, abs(im - mp.nint(im)))
    say('reduced formula, n=-50..400: max |log(Phi theta4) - log s(n)| =', mp.nstr(worst, 5), '; max dist(Im/2pi, Z) =', mp.nstr(imag_worst, 5))

    # exact integer recovery for n <= 120 at high precision
    S120 = S[:121]
    digits = len(str(S120[-1]))
    C2 = setup(digits + 60)
    w1h, w3h, qh, eta1h, eta3h, sigh = C2['w1'], C2['w3'], C2['q'], C2['eta1'], C2['eta3'], C2['sigma']
    th = mp.findroot(lambda x: mp.re(C2['wp'](w3h + x)), t)
    if abs(C2['wpd'](w3h + th) - 1) > mp.mpf(10) ** (-20):
        th = 2 * w1h - th
    suh = sigh(w3h + th)
    consth = mp.log((2 * w1h / (mp.pi * C2['th1p'])) * 1j * qh ** (-mp.mpf(1) / 4))
    ok = True
    for n in range(0, 121):
        y = (2 * n - 3) * th
        lphi = (2 * (n - 2) * eta3h * ((n - 1) * w3h + y) + eta1h * (w3h + y) ** 2 / (2 * w1h)
                - 1j * mp.pi * y / (2 * w1h) + consth - (2 * n - 3) ** 2 * mp.log(suh))
        val = mp.exp(lphi) * mp.jtheta(4, mp.pi * y / (2 * w1h), qh)
        if int(mp.nint(mp.re(val))) != S[n] or abs(mp.im(val)) > 0.25:
            ok = False
            say('  MISMATCH at n =', n)
    say(f'exact integer recovery n=0..120 at {mp.mp.dps} digits:', 'PASS' if ok else 'FAIL')

    # Bohr coefficients of L(n) = theta4(pi(2n-3)theta/2): c_m = (-1)^m q^{m^2} e^{-3 i pi m theta}
    mp.mp.dps = 30
    N = 20000
    thf = float(theta)
    import cmath, math
    qf = float(q)
    # use plain floats via the series for speed
    def L(n):
        x = (2 * n - 3) * thf / 2 * math.pi
        return 1 + 2 * sum((-1) ** m * qf ** (m * m) * math.cos(2 * m * x) for m in range(1, 12))
    for m in range(0, 4):
        acc = sum(L(n) * cmath.exp(-2j * math.pi * m * thf * n) for n in range(1, N + 1)) / N
        cm = (-1) ** m * qf ** (m * m) * cmath.exp(-3j * math.pi * m * thf)
        say(f'Bohr mean m={m}: empirical {acc:.6f}  vs c_m {cm:.6f}')

    # symmetric closed form: s(n) = K exp(D (n-3/2)^2) theta4(pi theta (n-3/2), q)
    mp.mp.dps = 60
    E1 = mp.re(a1)
    say('E/D =', mp.nstr(E1 / D, 30), ' (Corollary 4.5 proves E = -3D from s(n) = s(3-n))')
    say('Im(a2)/(2pi), Im(a1)/(2pi), Im(a0)/(2pi) =', mp.nstr(mp.im(a2) / (2 * mp.pi), 20), mp.nstr(mp.im(a1) / (2 * mp.pi), 20), mp.nstr(mp.im(a0) / (2 * mp.pi), 20))
    K = mp.exp(mp.re(a0) - 9 * D / 4)
    say('K = exp(F - 9D/4) =', mp.nstr(K, 30), '  F =', mp.nstr(mp.re(a0), 30))
    worst = mp.mpf(0)
    for n in range(-50, 301):
        x = n - mp.mpf(3) / 2
        val = mp.log(K) + D * x * x + mp.log(mp.jtheta(4, mp.pi * theta * x, q))
        sn = S[n] if n >= 0 else S[3 - n]   # two-sided Somos-4 satisfies s(n) = s(3-n)
        worst = max(worst, abs(val - mp.log(sn)))
    say('closed form K e^{D(n-3/2)^2} theta4(pi theta (n-3/2)) vs s(n), -50 <= n <= 300: max |log diff| =', mp.nstr(worst, 5))
    # bounds on theta4 on the real line: 1 - 2 sum q^{m^2} <= theta4 <= 1 + 2 sum q^{m^2}
    tail = 2 * mp.nsum(lambda m: q ** (m * m), [1, mp.inf])
    say('theta4 range on R within [', mp.nstr(1 - tail, 10), ',', mp.nstr(1 + tail, 10), ']')
    say('ALL DONE')


if __name__ == '__main__':
    main()
