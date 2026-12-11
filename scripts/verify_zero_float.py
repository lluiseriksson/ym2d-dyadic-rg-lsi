#!/usr/bin/env python3
"""
50-Digit Outward-Rounded Interval & Exact-Rational Verifier for:
  "Linear-Exponent All-Coupling Log-Sobolev Inequalities for Two-Dimensional Lattice
   Yang-Mills Theory via Multiscale Dyadic Renormalization"
Author: Lluis Eriksson (Independent Researcher, Ostersund, Sweden)
License: MIT

Verification discipline:
  - Strict AST audit over this script: ZERO Python `float()` calls, ZERO float literals,
    ZERO `math` module references (`AST_AUDIT = (0, 0, 0)`).
  - Exact integer and `fractions.Fraction` arithmetic for all discrete/rational checks.
  - 50-digit outward-rounded `mpmath.iv` interval arithmetic (including EVERY series
    truncation tail bound evaluated strictly in `mp.iv` with directed outward rounding).
"""

import ast
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp

mp.iv.dps = 50


def iv_from_frac(q: Fraction):
    return mp.iv.mpf(q.numerator) / mp.iv.mpf(q.denominator)


def iv_pow10_neg(k: int):
    return mp.iv.mpf(1) / (mp.iv.mpf(10) ** k)


def iv_besseli(nu: int, x_iv):
    """Outward-rounded 50-digit enclosure of I_nu(x) for integer nu >= 0, x >= 0,
    with geometric tail remainder evaluated strictly in `mp.iv`."""
    half_x = x_iv / 2
    half_hi = mp.iv.mpf(half_x.b)
    half_hi_sq = half_hi * half_hi
    total = mp.iv.mpf(0)
    fact_m = 1
    fact_mnu = 1
    for k in range(1, nu + 1):
        fact_mnu *= k
    term_pow = half_x ** nu
    half_x_sq = half_x * half_x
    tol = iv_pow10_neg(52)
    m = 0
    while True:
        term = term_pow / (mp.iv.mpf(fact_m) * mp.iv.mpf(fact_mnu))
        total += term
        m += 1
        fact_m *= m
        fact_mnu *= (m + nu)
        term_pow = term_pow * half_x_sq
        # Ratio between consecutive terms a_{k+1}/a_k = (half_x)^2 / ((k+1)*(k+nu+1)) is strictly
        # decreasing in k >= m, so r_iv evaluated at k = m dominates every subsequent term ratio.
        r_iv = half_hi_sq / (mp.iv.mpf(m + 1) * mp.iv.mpf(m + nu + 1))
        if r_iv.b < iv_from_frac(Fraction(1, 4)).a:
            next_iv = mp.iv.mpf(term_pow.b) / (mp.iv.mpf(fact_m) * mp.iv.mpf(fact_mnu))
            tail_iv = next_iv / (mp.iv.mpf(1) - r_iv)
            scale_iv = mp.iv.mpf(total.a) + iv_pow10_neg(300)
            if tail_iv.b < (tol * scale_iv).a:
                return total + mp.iv.mpf([0, tail_iv.b])


def iv_u1_heat_kernel(t_iv, theta_iv):
    """Outward-rounded 50-digit U(1) heat kernel via Poisson summation on S^1,
    with tail evaluated strictly in `mp.iv`."""
    pi_iv = mp.iv.pi
    pref = mp.iv.sqrt(pi_iv / t_iv)
    four_t = 4 * t_iv
    M = 4
    while True:
        u_min_iv = (2 * M + 1) * pi_iv
        exp_arg = (u_min_iv * u_min_iv) / four_t
        if exp_arg.a > 160:
            break
        M += 2
    s = mp.iv.mpf(0)
    for m in range(-M, M + 1):
        u = theta_iv + 2 * m * pi_iv
        s += mp.iv.exp(-(u * u) / four_t)
    u_min_iv = (2 * M + 1) * pi_iv
    first_tail_iv = 2 * mp.iv.exp(-(u_min_iv * u_min_iv) / four_t)
    ratio_iv = mp.iv.exp(-(4 * pi_iv * pi_iv * (2 * M + 1)) / four_t)
    assert ratio_iv.b < iv_from_frac(Fraction(1, 2)).a
    tail_iv = first_tail_iv / (mp.iv.mpf(1) - ratio_iv)
    return pref * (s + mp.iv.mpf([0, tail_iv.b]))


def iv_su2_heat_kernel_fourier(t_iv, theta_iv):
    """Outward-rounded 50-digit SU(2) heat kernel (g_HS: -Delta eigs = n(n+2)/2),
    with truncation tail evaluated strictly in `mp.iv`."""
    pi_iv = mp.iv.pi
    tol = iv_pow10_neg(52)
    N = 12
    while True:
        term_iv = mp.iv.mpf((N + 1) ** 2) * mp.iv.exp(-t_iv * (N * (N + 2)) / 2)
        if term_iv.b < tol.a:
            break
        N += 10
    s = mp.iv.mpf(0)
    is_zero = (theta_iv.a == 0 and theta_iv.b == 0)
    is_pi = (abs(theta_iv - pi_iv).b < iv_pow10_neg(45).a)
    for n in range(N):
        if is_zero:
            chi = mp.iv.mpf(n + 1)
        elif is_pi:
            chi = mp.iv.mpf((n + 1) if (n % 2 == 0) else -(n + 1))
        else:
            chi = mp.iv.sin((n + 1) * theta_iv) / mp.iv.sin(theta_iv)
        s += (n + 1) * mp.iv.exp(-t_iv * (n * (n + 2)) / 2) * chi
    term_N_iv = mp.iv.mpf((N + 1) ** 2) * mp.iv.exp(-t_iv * (N * (N + 2)) / 2)
    r_iv = (mp.iv.mpf((N + 2) ** 2) / mp.iv.mpf((N + 1) ** 2)) * mp.iv.exp(-t_iv * (N + 1))
    assert r_iv.b < iv_from_frac(Fraction(1, 2)).a
    tail_iv = term_N_iv / (mp.iv.mpf(1) - r_iv)
    return s + mp.iv.mpf([-tail_iv.b, tail_iv.b])


def iv_so3_heat_kernel_fourier(t_iv, theta_iv):
    """Outward-rounded 50-digit SO(3) heat kernel (g_HS: -Delta eigs = j(j+1)/2),
    with truncation tail evaluated strictly in `mp.iv`."""
    pi_iv = mp.iv.pi
    tol = iv_pow10_neg(52)
    N = 15
    while True:
        term_iv = mp.iv.mpf((2 * N + 1) ** 2) * mp.iv.exp(-t_iv * (N * (N + 1)) / 2)
        if term_iv.b < tol.a:
            break
        N += 10
    s = mp.iv.mpf(0)
    is_zero = (theta_iv.a == 0 and theta_iv.b == 0)
    is_pi = (abs(theta_iv - pi_iv).b < iv_pow10_neg(45).a)
    for j in range(N):
        if is_zero:
            chi = mp.iv.mpf(2 * j + 1)
        elif is_pi:
            chi = mp.iv.mpf(1 if (j % 2 == 0) else -1)
        else:
            chi = mp.iv.sin((mp.iv.mpf(2 * j + 1) / 2) * theta_iv) / mp.iv.sin(theta_iv / 2)
        s += (2 * j + 1) * mp.iv.exp(-t_iv * (j * (j + 1)) / 2) * chi
    term_N_iv = mp.iv.mpf((2 * N + 1) ** 2) * mp.iv.exp(-t_iv * (N * (N + 1)) / 2)
    r_iv = (mp.iv.mpf((2 * N + 3) ** 2) / mp.iv.mpf((2 * N + 1) ** 2)) * mp.iv.exp(-t_iv * (N + 1))
    assert r_iv.b < iv_from_frac(Fraction(1, 2)).a
    tail_iv = term_N_iv / (mp.iv.mpf(1) - r_iv)
    return s + mp.iv.mpf([-tail_iv.b, tail_iv.b])


def iv_li_yau_floor(D: int, diam_sq_iv, t_iv):
    """Explicit Haar-averaged Li-Yau floor: (2Dt/(diam^2+2Dt))^(D/2) * e^(-D/2) * exp(-diam^2/(4t))."""
    two_Dt = 2 * D * t_iv
    alpha = two_Dt / (diam_sq_iv + two_Dt)
    return (alpha ** (mp.iv.mpf(D) / 2)) * mp.iv.exp(-mp.iv.mpf(D) / 2) * mp.iv.exp(-diam_sq_iv / (4 * t_iv))


def exact_comb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= (n - k + i)
        den *= i
    return num // den


def cert_c01_balanced_partition_and_rg() -> dict:
    """C01 (Exact Fraction/Int): Balanced binary partition, geometric series, Frobenius partition, p x q merge."""
    checks = 0
    test_Ls = list(range(1, 101)) + [127, 128, 129, 255, 256, 257, 511, 512, 1000, 4096, 9999]
    for J in range(0, 7):
        for L in test_Ls:
            if L >= (1 << J):
                M = J
                R = L // (1 << J)
                assert R >= 1
                q_lo = L // R
                q_hi = (L + R - 1) // R
                assert (1 << M) <= q_lo <= q_hi <= (1 << (M + 1)) - 1
                intervals = [q_hi] * (L % R) + [q_lo] * (R - (L % R))
            else:
                M = L.bit_length() - 1
                intervals = [L]
            assert sum(intervals) == L
            checks += 1
            for k in range(M, 0, -1):
                for ell in intervals:
                    assert (1 << k) <= ell <= (1 << (k + 1))
                    assert ell * ell >= (4 ** k)
                    assert 4 * ell <= 8 * (1 << k)
                next_int = []
                for ell in intervals:
                    a = ell // 2
                    b = (ell + 1) // 2
                    assert a + b == ell
                    assert (1 << (k - 1)) <= a <= (1 << k)
                    assert (1 << (k - 1)) <= b <= (1 << k)
                    next_int.extend([a, b])
                intervals = next_int
            for ell in intervals:
                assert 1 <= ell <= 2
            unit = []
            for ell in intervals:
                if ell == 2:
                    unit.extend([1, 1])
                else:
                    unit.append(1)
            assert len(unit) == L
            checks += 1

    # Geometric series exact Fraction verification
    for M in range(1, 16):
        s = sum(Fraction(4, 4 ** (k - 1)) for k in range(1, M + 1))
        assert s < Fraction(16, 3)
        assert s == Fraction(16, 3) * (1 - Fraction(1, 4 ** M))
        checks += 1

    # Arbitrary p x q merge segment count identity for 1 <= p, q <= 10
    for p in range(1, 11):
        for q in range(1, 11):
            assert q * (p - 1) + p * (q - 1) == (p * q - 1) + (p - 1) * (q - 1)
            checks += 1

    # SO(3) Frobenius {3, 4, 5, 6} -> {2, 3} partition for all L in [4, 500]
    for L in range(4, 501):
        if L == 4:
            parts = [4]
        elif L == 5:
            parts = [5]
        elif L == 6:
            parts = [6]
        elif L == 7:
            parts = [3, 4]
        else:
            r = L % 4
            if r == 0:
                parts = [4] * (L // 4)
            elif r == 1:
                parts = [4] * (L // 4 - 1) + [5]
            elif r == 2:
                parts = [4] * (L // 4 - 1) + [6]
            else:
                parts = [4] * (L // 4 - 2) + [5, 6]
        assert sum(parts) == L
        for p in parts:
            assert 3 <= p <= 6
            sub = [3] if p == 3 else ([2, 2] if p == 4 else ([2, 3] if p == 5 else [3, 3]))
            assert sum(sub) == p
            assert len(sub) <= 2
            for s_len in sub:
                assert 2 <= s_len <= 3
        checks += 1

    return {"status": "PASS", "checks": checks}


def cert_c02_li_yau_sanity() -> dict:
    """C02 (50-digit outward-rounded sanity check): Li-Yau heat-kernel floor on U(1), SU(2), SO(3)."""
    checks = 0
    pi_iv = mp.iv.pi
    thetas = [mp.iv.mpf(0), pi_iv / 2, pi_iv]

    for t_frac in [Fraction(1, 50), Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(1, 1), Fraction(3, 1)]:
        t_iv = iv_from_frac(t_frac)
        ly = iv_li_yau_floor(1, pi_iv * pi_iv, t_iv)
        for th in thetas:
            pt = iv_u1_heat_kernel(t_iv, th)
            assert pt.a > ly.b
            checks += 1

    for t_frac in [Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(1, 1), Fraction(2, 1)]:
        t_iv = iv_from_frac(t_frac)
        ly = iv_li_yau_floor(3, 2 * pi_iv * pi_iv, t_iv)
        for th in thetas:
            pt = iv_su2_heat_kernel_fourier(t_iv, th)
            assert pt.a > ly.b
            checks += 1

    for t_frac in [Fraction(1, 4), Fraction(1, 2), Fraction(1, 1), Fraction(2, 1)]:
        t_iv = iv_from_frac(t_frac)
        ly = iv_li_yau_floor(3, 2 * pi_iv * pi_iv, t_iv)
        for th in thetas:
            pt = iv_so3_heat_kernel_fourier(t_iv, th)
            assert pt.a > ly.b
            checks += 1

    return {"status": "PASS", "checks": checks}


def cert_c03_paley_zygmund_and_osc_sanity() -> dict:
    """C03 (Exact Fraction + 50-digit sanity check): Paley-Zygmund floor & U(1) oscillation decay."""
    checks = 0
    for p0 in [Fraction(3, 10), Fraction(1, 2), Fraction(1, 21)]:
        for k in [1, 2, 3, 4, 8, 16, 25]:
            prob = Fraction(0, 1)
            for r in range(k + 1):
                if 2 * r >= p0 * k:
                    prob += exact_comb(k, r) * (p0 ** r) * ((1 - p0) ** (k - r))
            assert prob >= p0 / 4
            checks += 1

    # U(1) finite-grid convolution oscillation sanity check (assuming symmetric-decreasing
    # unimodality on S^1, so extrema of w_beta^{*k} lie at theta = 0 and theta = pi).
    pi_iv = mp.iv.pi
    p0_u1 = iv_from_frac(Fraction(3, 10))
    A0_u1 = (pi_iv * pi_iv) / p0_u1
    for beta_int in [1, 2, 5, 10, 20]:
        b_iv = mp.iv.mpf(beta_int)
        I0 = iv_besseli(0, b_iv)
        N_max = 60 + 2 * beta_int
        ratios = [iv_besseli(n, b_iv) / I0 for n in range(1, N_max + 1)]
        fact_tail = 1
        for j in range(1, N_max + 2):
            fact_tail *= j
        r_tail_iv = ((b_iv / 2) ** (N_max + 1)) / mp.iv.mpf(fact_tail)
        step_iv = b_iv / (2 * (N_max + 2))
        assert step_iv.b < iv_from_frac(Fraction(1, 2)).a
        for k in [1, 2, 4, 8, 16]:
            tail_iv = (2 * (r_tail_iv ** k)) / (mp.iv.mpf(1) - step_iv)
            w0 = mp.iv.mpf(1) + 2 * sum(r ** k for r in ratios) + mp.iv.mpf([0, tail_iv.b])
            wpi = mp.iv.mpf(1) + 2 * sum(((-1) ** (idx + 1)) * (r ** k) for idx, r in enumerate(ratios)) + mp.iv.mpf([-tail_iv.b, tail_iv.b])
            if k == 1:
                osc = 2 * b_iv
            else:
                assert wpi.a > 0
                osc = mp.iv.log(w0 / wpi)
            rhs = A0_u1 * b_iv / k + mp.iv.log(2 * mp.iv.sqrt(2 * pi_iv * b_iv)) + mp.iv.log(4 / p0_u1) + pi_iv / 4
            assert osc.b < rhs.a
            checks += 1

    return {"status": "PASS", "checks": checks}


def cert_c04_u1_and_su2_two_regime_poisson() -> dict:
    """C04 (Rigorous 50-digit outward-rounded certificates): U(1) and two-regime SU(2) Poisson minorizations."""
    checks = 0
    pi_iv = mp.iv.pi

    # --- 1. U(1) analytic certificates (all beta >= 1, all theta in [-pi, pi]) ---
    # Discharge EVERY Lean Section 4 real-constant bracket hypothesis one-to-one in 50-digit mpmath.iv:
    assert pi_iv.a > iv_from_frac(Fraction(31415, 10000)).b
    assert pi_iv.b < iv_from_frac(Fraction(31416, 10000)).a
    assert (pi_iv * pi_iv).b < iv_from_frac(Fraction(987, 100)).a
    assert (pi_iv ** 3).b < iv_from_frac(Fraction(31007, 1000)).a
    assert mp.iv.exp(iv_from_frac(Fraction(1, 4))).b < iv_from_frac(Fraction(12841, 10000)).a
    assert mp.iv.sqrt(2).b < iv_from_frac(Fraction(14143, 10000)).a
    tail_u1 = 2 + mp.iv.exp(-2 * pi_iv * pi_iv) + 2 * mp.iv.exp(-4 * pi_iv * pi_iv) / (1 - mp.iv.exp(-4 * pi_iv * pi_iv))
    assert tail_u1.b < iv_from_frac(Fraction(2001, 1000)).a
    p0_u1_cert = (2 / pi_iv) / tail_u1
    assert p0_u1_cert.a > iv_from_frac(Fraction(3, 10)).b
    assert p0_u1_cert.a > iv_from_frac(Fraction(31830988, 100000000)).b
    A0_u1_cert = (pi_iv * pi_iv) / iv_from_frac(Fraction(3, 10))
    assert A0_u1_cert.b < 33
    # Midpoint Riemann lower bound on e^{-beta} I_0(beta):
    # (e^{-1/8} + e^{-1/2}) / (2*pi) > 1 / (2*sqrt(2*pi)), proving ||w_beta||_inf <= 2*sqrt(2*pi*beta) for all beta >= 1:
    u1_laplace_lhs = (mp.iv.exp(-iv_from_frac(Fraction(1, 8))) + mp.iv.exp(-iv_from_frac(Fraction(1, 2)))) / (2 * pi_iv)
    u1_laplace_rhs = mp.iv.mpf(1) / (2 * mp.iv.sqrt(2 * pi_iv))
    assert u1_laplace_lhs.a > u1_laplace_rhs.b
    checks += 11

    # U(1) numerical sanity checks
    for beta_int in [1, 2, 5, 10, 20, 50]:
        b_iv = mp.iv.mpf(beta_int)
        t0 = mp.iv.mpf(1) / (2 * b_iv)
        I0 = iv_besseli(0, b_iv)
        for m in range(0, 5):
            th = (pi_iv * m) / 4
            wb = mp.iv.exp(b_iv * mp.iv.cos(th)) / I0
            pt = iv_u1_heat_kernel(t0, th)
            assert (wb / pt).a > iv_from_frac(Fraction(3, 10)).b
            checks += 1

    # --- 2. SU(2) TWO-REGIME ANALYTIC + INTERVAL-COVERING CERTIFICATE (all beta >= 1, all theta in [0, pi]) ---
    # Regime 1: theta in [0, 3*pi/4].
    # Odd pairing g_k(t0, theta) = (g(2*pi*k + theta) - g(2*pi*k - theta)) / sin(theta), g(u) = u*exp(-beta*u^2).
    # For all k >= 1 and theta in [0, 3*pi/4]: u_min = 2*pi - 3*pi/4 = 5*pi/4;
    # 2*beta*u_min^2 >= 2*(5*pi/4)^2 > 30 > 1, so g'(u) = (1 - 2*beta*u^2)*exp(-beta*u^2) < 0 strictly!
    # Therefore EVERY g_k(t0, theta) <= 0 on [0, 3*pi/4] with ZERO positive tail!
    u_min_reg1 = (5 * pi_iv) / 4
    assert (2 * u_min_reg1 * u_min_reg1).a > 30
    # Interval covering of theta/sin(theta) <= 3*pi*sqrt(2)/4 < 3.34 across 150 intervals on [0, 3*pi/4]:
    c_left = (3 * pi_iv * mp.iv.sqrt(2)) / 4
    assert c_left.b < iv_from_frac(Fraction(334, 100)).a
    N_left = 150
    for i in range(N_left):
        lo = (3 * pi_iv * i) / (4 * N_left)
        hi = (3 * pi_iv * (i + 1)) / (4 * N_left)
        if i == 0:
            # On [0, hi] with hi = pi/200: sin(theta) >= theta - theta^3/6 => theta/sin(theta) <= 1/(1 - hi^2/6)
            ratio_iv = mp.iv.mpf(1) / (mp.iv.mpf(1) - (hi * hi) / 6)
        else:
            # theta/sin(theta) is increasing on (0, pi), so max on [lo, hi] is at hi:
            ratio_iv = hi / mp.iv.sin(hi)
        assert ratio_iv.b < iv_from_frac(Fraction(334, 100)).a
        checks += 1

    # Regime 2: theta in [3*pi/4, pi].
    # Paired sum f_m(t0, theta) = (g(u_m) - g(v_m)) / sin(theta), u_m = theta + 2*pi*m, v_m = 2*pi*(m+1) - theta.
    # Here sin(theta) = sin(pi - theta) >= (2/pi)*(pi - theta) and v_m - u_m = 2*(pi - theta).
    # Verify f_0 bound <= 4.129 * exp(-2*beta*(1 - cos(theta))) over 200 intervals covering [3*pi/4, pi]:
    gap_su2 = (9 * pi_iv * pi_iv) / 16 - (2 + mp.iv.sqrt(2))
    assert gap_su2.a > iv_from_frac(Fraction(21, 10)).b
    c_right = 2 * pi_iv * ((9 * pi_iv * pi_iv) / 16) * mp.iv.exp(-gap_su2)
    assert c_right.b < iv_from_frac(Fraction(412, 100)).a
    N_right = 200
    for i in range(N_right):
        th_lo = (3 * pi_iv) / 4 + (pi_iv * i) / (4 * N_right)
        th_hi = (3 * pi_iv) / 4 + (pi_iv * (i + 1)) / (4 * N_right)
        delta_lo = th_lo * th_lo - 2 * (1 - mp.iv.cos(th_lo))
        assert delta_lo.a > iv_from_frac(Fraction(21, 10)).b
        # For delta_lo >= 1 and beta >= 1, beta*exp(-(beta-1)*delta_lo) <= 1, so the bound reduces to beta = 1:
        bound_i = 2 * pi_iv * (th_hi * th_hi) * mp.iv.exp(-delta_lo)
        assert bound_i.b < iv_from_frac(Fraction(4129, 1000)).a
        checks += 1

    # Rigorous infinite tail bound for sum_{m>=1} f_m(t0, theta) / exp(-2*beta*(1 - cos(theta))) on [3*pi/4, pi],
    # valid uniformly for ALL beta >= 1:
    # For every m >= 1 and theta in [3*pi/4, pi]:
    #   u_m >= 2*pi*m + 3*pi/4 > 2*pi*m,
    #   beta*(u_m^2 - 4) >= beta*(4*pi^2*m^2 - 4) >= 35*m^2 >= 35 > 1,
    #   2*pi*beta*u_m^2*exp(-beta*(u_m^2 - 4)) <= 2*pi * (4*pi^2*m^2 / (4*pi^2*m^2 - 4)) * (beta*(4*pi^2*m^2-4)*exp(-beta*(4*pi^2*m^2-4))).
    # Since x*exp(-x) is strictly decreasing for x >= 1, the RHS is maximized over beta >= 1 at beta = 1, giving
    #   T_m := 2*pi * 4*pi^2*m^2 * exp(-(4*pi^2*m^2 - 4)).
    # For m >= 1: T_{m+1}/T_m <= ((m+1)/m)^2 * exp(-4*pi^2*(2m+1)) <= 4 * exp(-12*pi^2) < 10^(-40)!
    # Hence sum_{m>=1} T_m <= T_1 / (1 - r_tail_su2) < 10^(-11)!
    T1_iv = 2 * pi_iv * (4 * pi_iv * pi_iv) * mp.iv.exp(-(4 * pi_iv * pi_iv - 4))
    r_su2_iv = 4 * mp.iv.exp(-12 * pi_iv * pi_iv)
    assert r_su2_iv.b < iv_pow10_neg(40).a
    tail_sum_su2_iv = T1_iv / (mp.iv.mpf(1) - r_su2_iv)
    assert tail_sum_su2_iv.b < iv_pow10_neg(11).a
    assert tail_sum_su2_iv.b < iv_from_frac(Fraction(970, 10**16)).a
    total_f_bound_iv = c_right + tail_sum_su2_iv
    assert total_f_bound_iv.b < iv_from_frac(Fraction(413, 100)).a

    p0_su2_cert = 8 / (iv_from_frac(Fraction(413, 100)) * mp.iv.exp(iv_from_frac(Fraction(1, 4))) * (pi_iv ** 3))
    assert p0_su2_cert.a > iv_from_frac(Fraction(1, 21)).b
    assert p0_su2_cert.a > iv_from_frac(Fraction(4865379, 100000000)).b
    A0_su2_cert = 42 * pi_iv * pi_iv
    assert A0_su2_cert.b < 415
    checks += 9

    # SU(2) numerical sanity checks via independent Fourier evaluation
    for beta_int in [1, 2, 5]:
        b_iv = mp.iv.mpf(beta_int)
        t0 = mp.iv.mpf(1) / (2 * b_iv)
        Z_su2 = iv_besseli(1, 2 * b_iv) / b_iv
        for m in range(0, 5):
            th = (pi_iv * m) / 4
            wb = mp.iv.exp(2 * b_iv * mp.iv.cos(th)) / Z_su2
            pt = iv_su2_heat_kernel_fourier(t0, th)
            assert (wb / pt).a > iv_from_frac(Fraction(1, 21)).b
            checks += 1

    return {
        "status": "PASS",
        "checks": checks,
        "p0_u1_lo": mp.nstr(p0_u1_cert.a, 12),
        "p0_su2_lo": mp.nstr(p0_su2_cert.a, 12),
        "A0_u1_hi": mp.nstr(A0_u1_cert.b, 12),
        "A0_su2_hi": mp.nstr(A0_su2_cert.b, 12),
        "su2_reg2_tail_hi": mp.nstr(tail_sum_su2_iv.b, 8),
    }


def cert_c05_antiferro_so3_and_so_odd() -> dict:
    """C05 (Outward-rounded 50-digit + Exact Fraction): Antiferromagnetic SO(3) & SO(2k+1) identity."""
    checks = 0
    pi_iv = mp.iv.pi

    # 1. Bessel monotonicity sanity checks (analytic proof is 1-line ODE in Section 5.1)
    for b_frac in [Fraction(1, 2), Fraction(1, 1), Fraction(5, 1), Fraction(10, 1), Fraction(25, 1)]:
        x_iv = iv_from_frac(2 * b_frac)
        I_vals = [iv_besseli(j, x_iv) for j in range(14)]
        denom = I_vals[0] + I_vals[1]
        for j in range(1, 13):
            assert I_vals[j - 1].a > I_vals[j].b
            hat_w_abs = (I_vals[j] + I_vals[j + 1]) / ((2 * j + 1) * denom)
            assert hat_w_abs.b < iv_from_frac(Fraction(1, 2 * j + 1)).a
            checks += 1

    # 2. n = 4 uniform oscillation certificate (valid for ALL beta <= 0)
    s_n4 = (pi_iv * pi_iv) / 8 - 1
    assert s_n4.b < iv_from_frac(Fraction(1, 4)).a
    osc_n4 = mp.iv.log((1 + s_n4) / (1 - s_n4))
    assert osc_n4.b < mp.iv.log(iv_from_frac(Fraction(5, 3))).a
    checks += 2

    # 3. n = 9 and n = 16 uniform C^0/C^1/C^2 bounds + Glauber-sweep Dobrushin-LSI margin (strictly outward-rounded mp.iv!)
    results_n = {}
    for n in [9, 16]:
        J_cut = 40
        e0 = mp.iv.mpf(0)
        e1 = mp.iv.mpf(0)
        e2 = mp.iv.mpf(0)
        for j in range(1, J_cut + 1):
            base = mp.iv.mpf(2 * j + 1) ** (2 - n)
            e0 += base
            e1 += (mp.iv.mpf(j) / mp.iv.sqrt(2)) * base
            e2 += (mp.iv.mpf(j * j) / 2) * base
        # Integral tail bounds evaluated strictly in mp.iv:
        base_cut = mp.iv.mpf(2 * J_cut + 1)
        tail_e0_iv = (base_cut ** (3 - n)) / (2 * (n - 3))
        tail_e1_iv = (mp.iv.mpf(1) / (2 * mp.iv.sqrt(2))) * (base_cut ** (4 - n)) / (2 * (n - 4))
        tail_e2_iv = (mp.iv.mpf(1) / 8) * (base_cut ** (5 - n)) / (2 * (n - 5))
        e0 = e0 + mp.iv.mpf([0, tail_e0_iv.b])
        e1 = e1 + mp.iv.mpf([0, tail_e1_iv.b])
        e2 = e2 + mp.iv.mpf([0, tail_e2_iv.b])
        cross_hess = e2 / (1 - e0) + (e1 / (1 - e0)) ** 2
        rho_e_lo = iv_from_frac(Fraction(1, 4)) * (((1 - e0) / (1 + e0)) ** 2)
        # Exact operator norm on T_{U_e}SO(3) x T_{U_{e'}}SO(3) is bounded by cross_hess (no factor of 3);
        # Random-scan Glauber Dobrushin LSI criterion (Prop. A.3(i)): rho_min * (1 - 2*eta - eta^2) > 1/5!
        eta = (46 * cross_hess) / rho_e_lo
        assert eta.b < iv_from_frac(Fraction(49, 1000)).a
        glauber_margin = rho_e_lo * (mp.iv.mpf(1) - 2 * eta - eta * eta)
        assert glauber_margin.a > iv_from_frac(Fraction(224, 1000)).b
        assert glauber_margin.a > iv_from_frac(Fraction(1, 5)).b
        if n == 9:
            # Explicit assertions for every decimal reported in Sec. 5.1 and every Lean Section 5 bracket parameter:
            assert e0.b < iv_from_frac(Fraction(47155, 10**8)).a
            assert e1.b < iv_from_frac(Fraction(34491, 10**8)).a
            assert e2.b < iv_from_frac(Fraction(26265, 10**8)).a
            assert cross_hess.b < iv_from_frac(Fraction(26289, 10**8)).a
            assert cross_hess.b < iv_from_frac(Fraction(263, 10**6)).a
            assert rho_e_lo.a > iv_from_frac(Fraction(24952, 10**5)).b
            assert rho_e_lo.a > iv_from_frac(Fraction(2495, 10**4)).b
            assert eta.b < iv_from_frac(Fraction(485, 10**4)).a
            assert glauber_margin.a > iv_from_frac(Fraction(22475, 10**5)).b
            checks += 9
        results_n[str(n)] = {
            "eps0_hi": mp.nstr(e0.b, 8),
            "eps1_hi": mp.nstr(e1.b, 8),
            "eps2_hi": mp.nstr(e2.b, 8),
            "cross_hess_hi": mp.nstr(cross_hess.b, 8),
            "eta_hi": mp.nstr(eta.b, 8),
            "glauber_margin_lo": mp.nstr(glauber_margin.a, 8),
        }
        checks += 5

    # 4. Exact Fraction SO(2k+1) antiferromagnetic character ratio (Proposition 5.1)
    for k in [1, 2, 3, 4]:
        for n in range(0, 13):
            dim_v = exact_comb(n + 2 * k, 2 * k) - exact_comb(n + 2 * k - 2, 2 * k)
            tr_sym_n = sum(((-1) ** j) * exact_comb(j + 2 * k - 1, 2 * k - 1) for j in range(0, n + 1))
            tr_sym_n2 = sum(((-1) ** j) * exact_comb(j + 2 * k - 1, 2 * k - 1) for j in range(0, n - 1)) if n >= 2 else 0
            chi_val = tr_sym_n - tr_sym_n2
            expected_chi = ((-1) ** n) * exact_comb(n + 2 * k - 2, 2 * k - 2)
            assert chi_val == expected_chi
            assert Fraction(chi_val, dim_v) == Fraction(((-1) ** n) * (2 * k - 1), 2 * n + 2 * k - 1)
            checks += 1

    return {"status": "PASS", "checks": checks, "so3_n_bounds": results_n}


def cert_c06_ast_and_lean_axiom_audit() -> dict:
    """C06: Strict Python AST audit (0 float/math) & Lean axiom-audit log integrity check."""
    checks = 0
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    float_calls = 0
    float_literals = 0
    math_refs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            float_calls += 1
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_literals += 1
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "math":
                    math_refs += 1
        if isinstance(node, ast.ImportFrom) and node.module == "math":
            math_refs += 1
        if isinstance(node, ast.Name) and node.id == "math":
            math_refs += 1
    assert (float_calls, float_literals, math_refs) == (0, 0, 0), (
        f"AST_AUDIT FAILED: {(float_calls, float_literals, math_refs)}"
    )
    checks += 1

    # Verify Lean axiom audit log if present in companion repo
    audit_path = Path(__file__).resolve().parent.parent / "lean" / "audit_axioms_output.txt"
    lean_audited_count = 0
    if audit_path.exists():
        lines = [ln.strip() for ln in audit_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        lean_audited_count = len(lines)
        assert lean_audited_count == 47
        for ln in lines:
            assert "sorryAx" not in ln
            assert "Classical.choice" not in ln
            assert "ofReduceBool" not in ln
        checks += lean_audited_count

    return {
        "status": "PASS",
        "checks": checks,
        "ast_audit": [float_calls, float_literals, math_refs],
        "lean_audited_theorems": lean_audited_count,
    }


def run_all_certificates() -> dict:
    report = {
        "C01_balanced_partition_and_rg": cert_c01_balanced_partition_and_rg(),
        "C02_li_yau_sanity": cert_c02_li_yau_sanity(),
        "C03_paley_zygmund_and_osc_sanity": cert_c03_paley_zygmund_and_osc_sanity(),
        "C04_u1_and_su2_two_regime_poisson": cert_c04_u1_and_su2_two_regime_poisson(),
        "C05_antiferro_so3_and_so_odd": cert_c05_antiferro_so3_and_so_odd(),
        "C06_ast_and_lean_axiom_audit": cert_c06_ast_and_lean_axiom_audit(),
    }
    total_checks = sum(v["checks"] for v in report.values())
    payload = json.dumps(report, sort_keys=True)
    report_sha256 = hashlib.sha256(payload.encode("utf-8")).hexdigest()
    return {
        "overall": "PASS_INTERVAL_AND_EXACT_Q",
        "mpmath_version": mp.__version__,
        "lean_toolchain": "leanprover/lean4:v4.36.0",
        "total_checks": total_checks,
        "report_payload_sha256": report_sha256,
        "certificates": report,
    }


if __name__ == "__main__":
    res = run_all_certificates()
    print(json.dumps(res, indent=2, sort_keys=True))
    sys.exit(0)

