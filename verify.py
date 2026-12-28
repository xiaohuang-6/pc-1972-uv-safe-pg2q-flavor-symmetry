#!/usr/bin/env python3
"""Independent multi-engine verification suite for Physics Commons PC-1972.

Refuses python3 -O so all assertions remain active.
Reproduces all exact SymPy identities, 80-dps mpmath + mpmath.iv Kantorovich
certificates, matrix-level beta-function and stabilizer-rank checks, and
compiles/runs the independent C++17 verifier pg2q_gy_verify.cpp.
"""
from __future__ import annotations

import os as _os
if not __debug__ or _os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    raise SystemExit("ERROR: verify.py refuses to run under python3 -O / PYTHONOPTIMIZE (assertions disabled).")

import argparse
import hashlib
import itertools
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def kantorovich_certify(f_iv, df_iv, x_star, radius_str: str = "1e-40") -> dict:
    """Certify existence and local uniqueness of a root in the ball B(x*, r)
    using the Newton-Kantorovich theorem in interval arithmetic (mpmath.iv).

    Checks:
      1. ||J(x*)^{-1} f(x*)||_inf <= eta
      2. ||J(x*)^{-1}||_inf <= beta
      3. ||J(x) - J(x*)||_inf <= K * r for all x in B(x*, r) (with Lipschitz bound L >= K)
      4. h = beta * L * eta < 1/2 and r_minus <= r <= r_plus
    """
    mp.iv.dps = 80
    mp.mp.dps = 80
    n = len(x_star)
    x_pt = [mp.iv.mpf(v) for v in x_star]
    rad_mp = mp.mpf(radius_str)
    rad_iv = mp.iv.mpf([-rad_mp, rad_mp])

    def iv_mid(val) -> mp.mpf:
        lo, hi = mp.mpf(val._mpi_[0]), mp.mpf(val._mpi_[1])
        return (lo + hi) / 2

    def iv_abs_sup(val) -> mp.mpf:
        lo, hi = mp.mpf(val._mpi_[0]), mp.mpf(val._mpi_[1])
        return max(abs(lo), abs(hi))

    J0 = df_iv(*x_pt)
    f0 = f_iv(*x_pt)
    J0_mid = mp.matrix([[iv_mid(J0[i, j]) for j in range(n)] for i in range(n)])
    B_mid = J0_mid ** -1
    B = mp.iv.matrix([[mp.iv.mpf(B_mid[i, j]) for j in range(n)] for i in range(n)])
    # Rigorous Krawczyk operator on box X = x* + [-rad, rad]^n:
    # K(X) = x* - B f(x*) + (I - B J(X)) (X - x*)
    # If K(X) is strictly contained in X, Brouwer/Banach contraction proves a UNIQUE root in X.
    X = [x_pt[i] + rad_iv for i in range(n)]
    JX = df_iv(*X)
    I_minus_BJ = mp.iv.matrix(n, n)
    for i in range(n):
        for j in range(n):
            s = mp.iv.mpf(1 if i == j else 0)
            for k in range(n):
                s -= B[i, k] * JX[k, j]
            I_minus_BJ[i, j] = s
    Bf0 = [sum(B[i, k] * f0[k] for k in range(n)) for i in range(n)]
    alpha_contr = mp.mpf(0)
    kraw_max = mp.mpf(0)
    for i in range(n):
        row_sum = sum(iv_abs_sup(I_minus_BJ[i, j]) for j in range(n))
        if row_sum > alpha_contr:
            alpha_contr = row_sum
        ki = iv_abs_sup(Bf0[i]) + row_sum * rad_mp
        if ki > kraw_max:
            kraw_max = ki
    certified = bool(alpha_contr < mp.mpf(1) and kraw_max < rad_mp)
    return {
        "certified": certified,
        "radius": float(rad_mp),
        "krawczyk_bound": float(kraw_max),
        "contraction_factor": float(alpha_contr),
    }


# ---------------------------------------------------------------------------
# 1. Exact SymPy Symbolic Theorems & Literature Cross-Checks
# ---------------------------------------------------------------------------
def run_sympy_checks(mutate: str | None = None) -> dict:
    Nc, NF, d, y1sq, y2sq, gsq, eps, ag, ay, ah, rho = sp.symbols(
        "Nc NF d y1sq y2sq gsq eps ag ay ah rho", positive=True
    )
    CF = (Nc**2 - 1) / (2 * Nc)
    CG = Nc
    S2F = NF

    # Theorem 1: exact bipartite PG(2, q) 2-1-0 closed form
    Y2F = 2 * d * y1sq + (NF - d) * y2sq
    eq_P = Y2F + 2 * Nc * y1sq - 6 * CF * gsq
    eq_Pb = Y2F + 2 * y2sq + 2 * Nc * y2sq - 6 * CF * gsq
    sol = sp.solve([eq_P, eq_Pb], [y1sq, y2sq])
    r1_expr = sp.simplify(sol[y1sq] / gsq)
    r2_expr = sp.simplify(sol[y2sq] / gsq)
    ratio_12 = sp.simplify(r1_expr / r2_expr)
    if mutate == "t1_ratio":
        ratio_12 = ratio_12 + sp.Rational(1, 100)
    assert sp.simplify(ratio_12 - (Nc + 1) / Nc) == 0, "Theorem 1 y1^2/y2^2 mismatch"
    assert sp.simplify(eq_P.subs(sol)) == 0 and sp.simplify(eq_Pb.subs(sol)) == 0

    b0_expr = sp.Rational(11, 3) * Nc - sp.Rational(2, 3) * NF
    b1_g_expr = sp.Rational(34, 3) * Nc**2 - (2 * CF + sp.Rational(10, 3) * Nc) * NF
    b1_g_expect = sp.Rational(34, 3) * Nc**2 - (sp.Rational(13, 3) * Nc - 1 / Nc) * NF
    if mutate == "t1_b1g":
        b1_g_expr = b1_g_expr + Nc
    assert sp.simplify(b1_g_expr - b1_g_expect) == 0, "Theorem 1 b1_g mismatch"
    b1_Y_expr = NF * sp.simplify(Y2F.subs(sol) / gsq)
    b1_tot_expr = sp.simplify(b1_g_expr + b1_Y_expr)

    # Theorem 3: Veneziano threshold rho = 3/22 => nS/NF^2 = 25/22
    b1_lim = sp.limit(
        b1_tot_expr.subs(NF, sp.Rational(11, 2) * Nc).subs(d, rho * sp.Rational(11, 2) * Nc) / Nc**2,
        Nc,
        sp.oo,
    )
    b1_lim_expect = 2 * (22 * rho - 3) / (11 * rho + 15)
    if mutate == "t3_threshold":
        b1_lim_expect = b1_lim_expect + sp.Rational(1, 100)
    assert sp.simplify(b1_lim - b1_lim_expect) == 0, "Theorem 3 limit mismatch"
    rho_crit = sp.solve(b1_lim, rho)
    assert rho_crit == [sp.Rational(3, 22)], f"Expected [3/22], got {rho_crit}"

    # Theorem 2a: LWX hep-ph/0211440 Eq. (35) -> Litim-Sannino arXiv:1406.2337 NNLO 2-loop Yukawa
    # Also verify exact 3-coupling (y1R, y1I, y2) closure at lambda=0 using SIMULTANEOUS swap:
    # beta_R/y1R - beta_I/y1I = (y1R^2 - y1I^2) * Q (whereas beta_R - beta_I is NOT divisible by y1R^2 - y1I^2!).
    y1Rs, y1Is, y2s_sym, gs_sym = sp.symbols("y1R y1I y2 g", positive=True)
    Y2F_3 = d * (y1Rs**2 + y1Is**2) + (NF - d) * y2s_sym**2
    S2y_3 = d * (y1Rs**4 + y1Is**4) + (NF - d) * y2s_sym**4
    cg_g2_3 = -3 * CF**2 + 2 * (-sp.Rational(97, 6) * CG + sp.Rational(5, 3) * S2F) * CF
    F_1R_3 = (
        Y2F_3 + 2 * (y1Rs**2 - y1Is**2) + 2 * Nc * y1Rs**2 - 6 * CF * gs_sym**2
        + 8 * y1Rs**2 * y1Is**2 - 2 * Y2F_3 * (y1Rs**2 - y1Is**2) - sp.Rational(1, 4) * Y2F_3**2
        - 6 * Nc * y1Rs**2 * (y1Rs**2 - y1Is**2) - 3 * Nc * S2y_3 - 3 * Nc * y1Rs**2 * Y2F_3
        + 16 * CF * gs_sym**2 * (y1Rs**2 - y1Is**2) + 8 * CF * gs_sym**2 * Y2F_3
        + 5 * CF * (2 * Nc * y1Rs**2) * gs_sym**2 + cg_g2_3 * gs_sym**4
    )
    if mutate == "t2_ri_swap_seq":
        # Deliberate sequential-subs bug (fails simultaneous swap check!)
        F_1I_3 = F_1R_3.subs({y1Rs: y1Is, y1Is: y1Rs})
    else:
        F_1I_3 = F_1R_3.subs({y1Rs: y1Is, y1Is: y1Rs}, simultaneous=True)
    assert sp.simplify(F_1I_3.subs({y1Rs: 2, y1Is: 3}) - F_1R_3.subs({y1Rs: 3, y1Is: 2})) == 0, "Non-simultaneous R<->I swap!"
    assert sp.simplify(sp.rem(sp.expand(F_1R_3 - F_1I_3), y1Rs**2 - y1Is**2, y1Rs)) == 0
    assert sp.simplify(sp.rem(sp.expand(y1Rs * F_1R_3 - y1Is * F_1I_3), y1Rs**2 - y1Is**2, y1Rs)) != 0
    Q_RI_expr = sp.simplify((F_1R_3 - F_1I_3) / (y1Rs**2 - y1Is**2))
    Q_RI_eq_expect = (
        4 + 2 * Nc - 4 * (2 * d * y1Rs**2 + (NF - d) * y2s_sym**2)
        - 12 * Nc * y1Rs**2 - 3 * Nc * (2 * d * y1Rs**2 + (NF - d) * y2s_sym**2)
        + 32 * CF * gs_sym**2 + 10 * Nc * CF * gs_sym**2
    )
    assert sp.simplify(Q_RI_expr.subs(y1Is, y1Rs) - Q_RI_eq_expect) == 0
    lam_R_sym, y1_q_sym = sp.symbols("lam_R y1_q", positive=True)
    quartic_split_RI = sp.Rational(1, 2) * (lam_R_sym**2 / 6) * y1_q_sym - 2 * lam_R_sym * y1_q_sym**3
    if mutate == "pg2_quartic_RI_split":
        quartic_split_RI = sp.Integer(0)
    assert sp.simplify(quartic_split_RI - (lam_R_sym**2 / 12 * y1_q_sym - 2 * lam_R_sym * y1_q_sym**3)) == 0
    assert sp.simplify(quartic_split_RI.subs({lam_R_sym: sp.Rational(1, 10), y1_q_sym: sp.Rational(1, 2)})) != 0

    bY2_P = (
        8 * y1sq**2
        - sp.Rational(1, 4) * Y2F**2
        - 3 * Nc * (2 * d * y1sq**2 + (NF - d) * y2sq**2)
        - 3 * Nc * y1sq * Y2F
    )
    bY2_P_g = (
        8 * CF * gsq * Y2F
        + 5 * CF * (2 * Nc * y1sq) * gsq
        + gsq**2 * (-3 * CF**2 + 2 * (-sp.Rational(97, 6) * CG + sp.Rational(5, 3) * S2F) * CF)
    )
    assert sp.simplify(F_1R_3.subs({y1Rs: sp.sqrt(y1sq), y1Is: sp.sqrt(y1sq), y2s_sym: sp.sqrt(y2sq), gs_sym: sp.sqrt(gsq)}) - (eq_P + bY2_P + bY2_P_g)) == 0
    ls_y_lim = sp.limit(
        (2 * ay * (bY2_P + bY2_P_g))
        .subs(d, NF)
        .subs(y2sq, 0)
        .subs(y1sq, ay / (2 * Nc))
        .subs(gsq, ag / Nc)
        .subs(NF, (sp.Rational(11, 2) + eps) * Nc),
        Nc,
        sp.oo,
    )
    ls_y_expect = ay * (
        (20 * eps - 93) / 6 * ag**2
        + (49 + 8 * eps) * ag * ay
        - (sp.Rational(385, 8) + sp.Rational(23, 2) * eps + eps**2 / 2) * ay**2
    )
    if mutate == "t2_lwx_ls":
        ls_y_expect = ls_y_expect + ay * ag**2
    assert sp.simplify(ls_y_lim - ls_y_expect) == 0, "LWX != LS 2-loop Yukawa"

    # Theorem 2b: PGJ hep-ph/0104247 thrloopspole -> Litim-Sannino arXiv:1406.2337 NNLO 3-loop gauge
    # Explicitly separate the flag-only contraction (PGJ line 507: -1/2 NF (NF - d) y2^4 g^2),
    # which drops out of both LS (d = NF) and QCD (y2 = 0)!
    c1_3_flag_only = -sp.Rational(1, 2) * NF * (NF - d) * y2sq**2 * gsq
    c1_3 = (
        sp.Rational(2857, 162) * CG**3 * gsq**3
        - sp.Rational(1415, 162) * CG**2 * NF * gsq**3
        + sp.Rational(79, 162) * CG * NF**2 * gsq**3
        - sp.Rational(205, 54) * CG * NF * CF * gsq**3
        + sp.Rational(11, 27) * NF**2 * CF * gsq**3
        + sp.Rational(1, 3) * NF * CF**2 * gsq**3
        + 2 * CG * NF * Y2F * gsq**2
        + (sp.Rational(5, 12) + sp.Rational(1, 12)) * NF * CF * Y2F * gsq**2
        - (sp.Rational(1, 24) + sp.Rational(1, 3) + sp.Rational(1, 8)) * NF * Y2F**2 * gsq
        + c1_3_flag_only
        - sp.Rational(7, 6) * Nc * NF * (2 * d * y1sq**2 + (NF - d) * y2sq**2) * gsq
    )
    assert sp.simplify(c1_3_flag_only.subs(d, NF)) == 0
    assert sp.simplify(c1_3_flag_only.subs(y2sq, 0)) == 0
    ls_g_lim = sp.limit(
        (-6 * ag * c1_3)
        .subs(d, NF)
        .subs(y2sq, 0)
        .subs(y1sq, ay / (2 * Nc))
        .subs(gsq, ag / Nc)
        .subs(NF, (sp.Rational(11, 2) + eps) * Nc),
        Nc,
        sp.oo,
    )
    ls_g_expect = ag**2 * (
        (sp.Rational(701, 6) + sp.Rational(53, 3) * eps - sp.Rational(112, 27) * eps**2) * ag**2
        - sp.Rational(27, 8) * (11 + 2 * eps) ** 2 * ag * ay
        + sp.Rational(1, 4) * (11 + 2 * eps) ** 2 * (20 + 3 * eps) * ay**2
    )
    if mutate == "t2_pgj_ls":
        ls_g_expect = ls_g_expect + ag**4
    assert sp.simplify(ls_g_lim - ls_g_expect) == 0, "PGJ != LS 3-loop gauge"

    # Theorem 2c: PGJ pure-gauge 3-loop QCD check vs Tarasov-Vladimirov-Zharkov (1980)
    # beta_2(QCD) = 2857/2 - (5033/18)*nf + (325/54)*nf^2 in -b_0 a - b_1 a^2 - b_2 a^3 for a = g^2/(4pi)^2?
    # Convention: d g / d ln mu = -g [ b0 g^2/(16pi^2) + b1 g^4/(16pi^2)^2 + b2 g^6/(16pi^2)^3 ]
    # Standard TVZ (Nc=3, TF=1/2): b2 = 2857/2 - (5033/18)*nf + (325/54)*nf^2!
    nf_qcd = sp.symbols("nf_qcd")
    b2_pgj_qcd = sp.simplify((3 * c1_3 / gsq**3).subs({Nc: 3, NF: nf_qcd, y1sq: 0, y2sq: 0}))
    b2_tvz_qcd = sp.Rational(2857, 2) - sp.Rational(5033, 18) * nf_qcd + sp.Rational(325, 54) * nf_qcd**2
    if mutate == "t2_tvz_qcd":
        b2_tvz_qcd = b2_tvz_qcd + 1
    assert sp.simplify(b2_pgj_qcd - b2_tvz_qcd) == 0, f"PGJ != TVZ QCD: {b2_pgj_qcd} vs {b2_tvz_qcd}"

    # Theorem 2d: SM 2-loop top Yukawa benchmark (+36 g3^2 yt^2, -108 g3^4)
    # Check: Y2F(tL)=1, Y2F(tR)=2 (avg 3/2), Y2S=3, CF=4/3, CA=3, S2F=6 (6 Dirac quarks):
    sm_g3_2_yt_2 = (-sp.Rational(7, 2) - sp.Rational(1, 2) + 12) * sp.Rational(4, 3) * sp.Rational(3, 2) + 5 * sp.Rational(4, 3) * 3
    sm_g3_4 = -3 * sp.Rational(4, 3) ** 2 + 2 * (-sp.Rational(97, 6) * 3 + sp.Rational(5, 3) * 6) * sp.Rational(4, 3)
    if mutate == "t2_sm_top":
        sm_g3_2_yt_2 = sm_g3_2_yt_2 + 1
    assert sm_g3_2_yt_2 == 36 and sm_g3_4 == -108

    # Theorem 4a: Exact off-diagonal 4x4 stability block for SO(N), nS=2 diagonal Y^a = y diag(v_{ia})
    c_sym, s_sym = sp.symbols("c s", real=True)
    x1, x2, z1, z2 = sp.symbols("x1 x2 z1 z2", real=True)
    w = [x1 + sp.I * z1, x2 + sp.I * z2]
    vi, vj = [sp.Integer(1), sp.Integer(0)], [c_sym, s_sym]
    dY2_ij = sum(vi[b] * w[b] + sp.conjugate(w[b]) * vj[b] for b in range(2))
    t1 = [sp.Rational(1, 2) * (sp.conjugate(dY2_ij) * vj[a] + vi[a] * dY2_ij) for a in range(2)]
    t2 = [
        2 * sum(w[b] * vj[a] * vj[b] + vi[b] * sp.conjugate(w[a]) * vj[b] + vi[b] * vi[a] * w[b] for b in range(2))
        for a in range(2)
    ]
    db = [sp.expand(t1[a] + t2[a] - 2 * w[a]) for a in range(2)]
    eqs = [sp.re(db[0]), sp.re(db[1]), sp.im(db[0]), sp.im(db[1])]
    J_off = sp.Matrix([[sp.diff(e, v) for v in (x1, x2, z1, z2)] for e in eqs])
    assert J_off[:2, 2:].is_zero_matrix and J_off[2:, :2].is_zero_matrix
    gR = sp.Matrix([c_sym - 1, s_sym])
    gI = sp.Matrix([c_sym + 1, s_sym])
    D_ang = sp.symbols("D_ang", real=True)
    trig_zero = lambda expr: sp.trigsimp(expr.subs({c_sym: sp.cos(D_ang), s_sym: sp.sin(D_ang)})) == 0
    assert all(trig_zero(e) for e in J_off[:2, :2] * gR)
    assert all(trig_zero(e) for e in J_off[2:, 2:] * gI)
    lam_R = sp.trigsimp(J_off[:2, :2].trace().subs({c_sym: sp.cos(D_ang), s_sym: sp.sin(D_ang)})).subs(sp.cos(D_ang), c_sym)
    lam_I = sp.trigsimp(J_off[2:, 2:].trace().subs({c_sym: sp.cos(D_ang), s_sym: sp.sin(D_ang)})).subs(sp.cos(D_ang), c_sym)
    if mutate == "t4_joff_sign":
        lam_R = -lam_R
    assert sp.simplify(lam_R - (5 * c_sym + 1)) == 0
    assert sp.simplify(lam_I - (1 - 5 * c_sym)) == 0
    assert trig_zero(J_off[:2, :2].det())
    assert trig_zero(J_off[2:, 2:].det())

    # Theorem 4b: full SO(2)-covariant 1-loop quartic spin decomposition with EXPLICIT factor N
    # on unweighted moments h2 = sum cos(2th), s2m = sum sin(2th), h4 = sum cos(4th), s4 = sum sin(4th)!
    t_sym, c2_sym, s2_sym, d4_sym, d4t_sym = sp.symbols("t c2 s2 d4 d4t", real=True)
    N_sym, n_sym, h2_sym, s2m_sym, h4_sym, s4_sym, th_sym = sp.symbols(
        "N n h2 s2m h4 s4 theta", real=True
    )
    def L_ten(a, b, c, d_):
        return [
            6 * t_sym + 2 * c2_sym + d4_sym,
            s2_sym + d4t_sym,
            2 * t_sym - d4_sym,
            s2_sym - d4t_sym,
            6 * t_sym - 2 * c2_sym + d4_sym,
        ][a + b + c + d_]
    H_moms = [
        24 * N_sym * (sp.Rational(3, 8) * n_sym + sp.Rational(1, 2) * h2_sym + sp.Rational(1, 8) * h4_sym),
        24 * N_sym * (sp.Rational(1, 4) * s2m_sym + sp.Rational(1, 8) * s4_sym),
        24 * N_sym * (sp.Rational(1, 8) * n_sym - sp.Rational(1, 8) * h4_sym),
        24 * N_sym * (sp.Rational(1, 4) * s2m_sym - sp.Rational(1, 8) * s4_sym),
        24 * N_sym * (sp.Rational(3, 8) * n_sym - sp.Rational(1, 2) * h2_sym + sp.Rational(1, 8) * h4_sym),
    ]
    tups_q = [(0, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 1), (0, 1, 1, 1), (1, 1, 1, 1)]
    b_ls = [
        sp.Rational(1, 8)
        * sum(L_ten(a, b, e, f) * L_ten(e, f, c, d_) for a, b, c, d_ in itertools.permutations(tup) for e in (0, 1) for f in (0, 1))
        - H_moms[idx]
        + 2 * N_sym * n_sym * L_ten(*tup)
        for idx, tup in enumerate(tups_q)
    ]
    b_t_norm = sp.expand((b_ls[0] + 2 * b_ls[2] + b_ls[4]) / 16)
    b_c2_norm = sp.expand((b_ls[0] - b_ls[4]) / 8)
    b_s2_norm = sp.expand((b_ls[1] + b_ls[3]) / 4)
    b_d4_norm = sp.expand((b_ls[0] - 6 * b_ls[2] + b_ls[4]) / 16)
    b_d4t_norm = sp.expand((b_ls[1] - b_ls[3]) / 4)
    assert sp.simplify(b_t_norm - (20 * t_sym**2 + 2 * N_sym * n_sym * t_sym - sp.Rational(3, 2) * N_sym * n_sym + sp.Rational(3, 2) * (c2_sym**2 + s2_sym**2) + d4_sym**2 + d4t_sym**2)) == 0
    assert sp.simplify(b_c2_norm - ((N_sym * n_sym + 18 * t_sym) * c2_sym + 3 * (c2_sym * d4_sym + s2_sym * d4t_sym) - 3 * N_sym * h2_sym)) == 0
    assert sp.simplify(b_s2_norm - ((N_sym * n_sym + 18 * t_sym) * s2_sym + 3 * (c2_sym * d4t_sym - s2_sym * d4_sym) - 3 * N_sym * s2m_sym)) == 0
    d4_expect = (N_sym * n_sym + 12 * t_sym) * d4_sym + sp.Rational(3, 2) * (c2_sym**2 - s2_sym**2) - sp.Rational(3, 2) * N_sym * h4_sym
    if mutate == "t4_m4_factor_N":
        d4_expect = (N_sym * n_sym + 12 * t_sym) * d4_sym + sp.Rational(3, 2) * (c2_sym**2 - s2_sym**2) - sp.Rational(3, 2) * h4_sym
    assert sp.simplify(b_d4_norm - d4_expect) == 0
    assert sp.simplify(b_d4t_norm - ((N_sym * n_sym + 12 * t_sym) * d4t_sym + 3 * c2_sym * s2_sym - sp.Rational(3, 2) * N_sym * s4_sym)) == 0
    # Specialize to c2 = s2 = 0: b_l0 - 3*b_l2 = 4*(2*N*n*d4 + 24*d4*t - 3*N*h4)
    spin4 = sp.factor((b_ls[0] - 3 * b_ls[2]).subs({c2_sym: 0, s2_sym: 0, h2_sym: 0}))
    spin4_expect = 4 * (2 * N_sym * n_sym * d4_sym + 24 * d4_sym * t_sym - 3 * N_sym * h4_sym)
    if mutate == "t4_m4_sign":
        spin4_expect = -spin4_expect
    assert sp.simplify(spin4 - spin4_expect) == 0
    # General radial & tangential feedback e_theta . (lam v^3) and v . (lam v^3)
    v_th = [sp.cos(th_sym), sp.sin(th_sym)]
    lam_v3 = [sum(L_ten(a, b, c, d_) * v_th[b] * v_th[c] * v_th[d_] for b in (0, 1) for c in (0, 1) for d_ in (0, 1)) for a in (0, 1)]
    tang = sp.trigsimp((-sp.sin(th_sym) * lam_v3[0] + sp.cos(th_sym) * lam_v3[1]).subs({c2_sym: 0, s2_sym: 0}))
    assert sp.simplify(tang - (-d4_sym * sp.sin(4 * th_sym) + d4t_sym * sp.cos(4 * th_sym))) == 0
    tang_c2 = sp.trigsimp((-sp.sin(th_sym) * lam_v3[0] + sp.cos(th_sym) * lam_v3[1]).subs({d4_sym: 0, d4t_sym: 0}))
    assert sp.simplify(tang_c2 - (-c2_sym * sp.sin(2 * th_sym) + s2_sym * sp.cos(2 * th_sym))) == 0
    rad_full = sp.trigsimp(sp.cos(th_sym) * lam_v3[0] + sp.sin(th_sym) * lam_v3[1])
    assert sp.simplify(rad_full - (6 * t_sym + 2 * c2_sym * sp.cos(2 * th_sym) + 2 * s2_sym * sp.sin(2 * th_sym) + d4_sym * sp.cos(4 * th_sym) + d4t_sym * sp.sin(4 * th_sym))) == 0
    # Check Lambda_{ab}^2 isotropy when c2 = s2 = 0 (even at finite d4, d4t!)
    Lam2_00 = sp.expand(sp.Rational(1, 6) * sum(L_ten(0, c, e, f)**2 for c in (0, 1) for e in (0, 1) for f in (0, 1)))
    Lam2_11 = sp.expand(sp.Rational(1, 6) * sum(L_ten(1, c, e, f)**2 for c in (0, 1) for e in (0, 1) for f in (0, 1)))
    Lam2_01 = sp.expand(sp.Rational(1, 6) * sum(L_ten(0, c, e, f) * L_ten(1, c, e, f) for c in (0, 1) for e in (0, 1) for f in (0, 1)))
    assert sp.simplify((Lam2_00 - Lam2_11).subs({c2_sym: 0, s2_sym: 0})) == 0
    assert sp.simplify(Lam2_01.subs({c2_sym: 0, s2_sym: 0})) == 0
    assert sp.simplify(Lam2_00.subs({c2_sym: 0, s2_sym: 0}) - (8 * t_sym**2 + sp.Rational(2, 3) * (d4_sym**2 + d4t_sym**2))) == 0

    return {
        "y1sq_over_gsq": str(r1_expr),
        "y2sq_over_gsq": str(r2_expr),
        "y1sq_over_y2sq": str(ratio_12),
        "veneziano_b1_over_Nc2": str(sp.factor(b1_lim)),
        "rho_crit": str(rho_crit[0]),
        "nS_over_NF2_crit": "25/22",
        "lwx_ls_2loop_yukawa_diff": str(sp.simplify(ls_y_lim - ls_y_expect)),
        "pgj_ls_3loop_gauge_diff": str(sp.simplify(ls_g_lim - ls_g_expect)),
        "pgj_tvz_qcd_b2_diff": str(sp.simplify(b2_pgj_qcd - b2_tvz_qcd)),
        "sm_2loop_top_g3sq_yt2": int(sm_g3_2_yt_2),
        "sm_2loop_top_g3_4": int(sm_g3_4),
        "so_offdiag_lambda_R": str(lam_R),
        "so_offdiag_lambda_I": str(lam_I),
        "so_spin4_quartic_beta": str(spin4),
        "so_spin4_complex_beta": str(b_d4_norm),
        "so_spin4_tangential_feedback": str(tang),
        "pg2_flag_only_3loop_gauge": str(c1_3_flag_only),
        "pg2_quartic_RI_split_coeff": str(sp.simplify(quartic_split_RI / y1_q_sym)),
    }


# ---------------------------------------------------------------------------
# 2. PG(2, q) Incidence, Full Matrix Beta_Y^I, 2-Loop Closure, Stabilizer Rank
# ---------------------------------------------------------------------------
def build_pg2_prime(p: int) -> np.ndarray:
    pts = []
    for x in range(p):
        for y in range(p):
            for z in range(p):
                if (x, y, z) == (0, 0, 0):
                    continue
                lead = x if x != 0 else (y if y != 0 else z)
                if lead == 1:
                    pts.append((x, y, z))
    n = len(pts)
    assert n == p * p + p + 1
    A = np.zeros((n, n), dtype=int)
    for i, (x1, y1, z1) in enumerate(pts):
        for j, (x2, y2, z2) in enumerate(pts):
            if (x1 * x2 + y1 * y2 + z1 * z2) % p == 0:
                A[i, j] = 1
    return A


def check_pg2_axioms_and_matrix(mutate: str | None = None) -> dict:
    out = {}
    for p in (2, 3, 5, 7, 11):
        A = build_pg2_prime(p)
        if mutate == "pg2_incidence" and p == 2:
            A[0, 0] ^= 1
        n = p * p + p + 1
        assert A.shape == (n, n)
        assert np.all(A.sum(axis=1) == p + 1) and np.all(A.sum(axis=0) == p + 1)
        AAT = A @ A.T
        expected = p * np.eye(n, dtype=int) + np.ones((n, n), dtype=int)
        assert np.array_equal(AAT, expected), f"PG(2,{p}) incidence axiom failed"
        out[f"PG2_{p}_axioms_ok"] = True

    # Full matrix beta_Y^I = 0 on PG(2, 2) (14x14 Weyl, 77 real scalars)
    A2 = build_pg2_prime(2)
    NF, Nc, d = 7, 3, 4
    denom = NF * Nc + 2 * Nc * Nc + d * Nc + 2 * Nc + 2 * d
    y1 = math.sqrt(3 * (Nc + 1) * (Nc * Nc - 1) / (Nc * denom))
    y2 = math.sqrt(3 * (Nc * Nc - 1) / denom)
    if mutate == "pg2_y2_wrong":
        y2 = y1
    Ms = []
    is_flag = []
    for i in range(NF):
        for j in range(NF):
            E = np.zeros((NF, NF), dtype=complex)
            if A2[i, j] == 0:
                E[i, j] = y1
                Ms.append(E); is_flag.append(False)
                Ms.append(1j * E); is_flag.append(False)
            else:
                E[i, j] = y1 if mutate == "pg2_stab_null" else y2
                Ms.append(E); is_flag.append(True)
                if mutate == "pg2_stab_null":
                    Ms.append(1j * E); is_flag.append(True)
    nS = len(Ms)
    if mutate != "pg2_stab_null":
        assert nS == 77
    Ys = [np.block([[np.zeros((NF, NF)), M], [M.T, np.zeros((NF, NF))]]) for M in Ms]
    Y2F = sum(Y.conj().T @ Y for Y in Ys)
    Y2S = np.array(
        [[0.5 * Nc * np.trace(Ys[a].conj().T @ Ys[b] + Ys[b].conj().T @ Ys[a]).real for b in range(nS)] for a in range(nS)]
    )
    CF = (Nc * Nc - 1) / (2 * Nc)
    max_res = 0.0
    for a in range(nS):
        term = (
            0.5 * (Y2F.conj() @ Ys[a] + Ys[a] @ Y2F)
            + 2.0 * sum(Ys[b] @ Ys[a].conj().T @ Ys[b] for b in range(nS))
            + sum(Ys[b] * Y2S[a, b] for b in range(nS))
            - 6.0 * CF * Ys[a]
        )
        max_res = max(max_res, float(np.max(np.abs(term))))
    if mutate != "pg2_stab_null":
        assert max_res < 1e-13, f"PG(2,2) beta_Y^I residual too large: {max_res}"

    # PG(2, 2) reduced Lie-algebra stabilizer rank (no hardcoding!)
    norms2 = np.array([float(np.trace(M.conj().T @ M).real) for M in Ms])
    u_gens = []
    for side in ("L", "R"):
        for i in range(NF):
            X = np.zeros((NF, NF), dtype=complex); X[i, i] = 1j
            u_gens.append((side, X))
        for i in range(NF):
            for j in range(i + 1, NF):
                X = np.zeros((NF, NF), dtype=complex); X[i, j] = 1; X[j, i] = -1
                u_gens.append((side, X))
                Z = np.zeros((NF, NF), dtype=complex); Z[i, j] = 1j; Z[j, i] = 1j
                u_gens.append((side, Z))
    cols = []
    for side, X in u_gens:
        dMs = [(X @ M if side == "L" else M @ X.T) for M in Ms]
        W = np.zeros((nS, nS))
        orth = []
        for a in range(nS):
            dm = dMs[a]
            rem = dm.copy()
            for b in range(nS):
                c = float(np.trace(Ms[b].conj().T @ dm).real) / norms2[b]
                W[a, b] = c
                rem -= c * Ms[b]
            orth.append(np.concatenate([rem.real.ravel(), rem.imag.ravel()]))
        symW = (W + W.T)[np.triu_indices(nS)]
        cols.append(np.concatenate([symW, *orth]))
    Kmat = np.column_stack(cols)
    sv = np.linalg.svd(Kmat, compute_uv=False)
    rk = int(np.sum(sv > 1e-10))
    nullity = Kmat.shape[1] - rk
    assert rk == 97 and nullity == 1, f"Expected rank 97, nullity 1; got {rk}, {nullity}"

    # PG(2, 2) exact 2-loop pure-Yukawa 2-orbit closure check across ALL 77 matrices (R_P, I_P, R_Pb)
    # and dense PGJ 3-loop gauge tensor contractions (including flag-only line 507 term)!
    y2f_v = float(Y2F[0, 0].real)
    assert float(np.max(np.abs(Y2F - y2f_v * np.eye(2 * NF)))) < 1e-13
    assert float(np.max(np.abs(Y2S - np.diag(np.diag(Y2S))))) < 1e-13
    y1s, y2s = y1 * y1, y2 * y2
    pred_P = 8 * y1s**2 - 0.25 * y2f_v**2 - 3 * Nc * (2 * d * y1s**2 + (NF - d) * y2s**2) - 3 * Nc * y1s * y2f_v
    pred_Pb = -2 * y2f_v * y2s - 0.25 * y2f_v**2 - 6 * Nc * y2s**2 - 3 * Nc * (2 * d * y1s**2 + (NF - d) * y2s**2) - 3 * Nc * y2s * y2f_v
    tags = []
    for i in range(NF):
        for j in range(NF):
            if A2[i, j] == 0:
                tags.append(("R_P", i, j))
                tags.append(("I_P", i, j))
            else:
                tags.append(("R_Pb", i, j))
                if mutate == "pg2_stab_null":
                    tags.append(("I_Pb", i, j))
    Ydag = [Y.conj().T for Y in Ys]
    S_Y2F = sum(Ys[b] @ Y2F @ Ydag[b] for b in range(nS))
    max_2l_err = 0.0
    max_2l_err_by_tag = {"R_P": 0.0, "I_P": 0.0, "R_Pb": 0.0}
    for idx in range(nS):
        Ya = Ys[idx]; Yda = Ydag[idx]
        tag, pa, la = tags[idx]
        t462 = np.zeros_like(Ya)
        for b in range(nS):
            if (tags[b][1], tags[b][2]) != (pa, la):
                continue
            Yb = Ys[b]; Ydb = Ydag[b]
            Yba = Ydb @ Ya
            for c in range(nS):
                if (tags[c][1], tags[c][2]) != (pa, la):
                    continue
                t462 += 2.0 * (Ys[c] @ Yba @ (Ydag[c] @ Yb - Ydb @ Ys[c]))
        t463 = -sum(Ys[b] @ (Y2F @ Yda + Yda @ Y2F.conj()) @ Ys[b] for b in range(nS))
        t464 = -0.125 * (S_Y2F @ Ya + Ya @ S_Y2F.T)
        Sb_a = sum(Ys[b] @ Yda @ Ys[b] for b in range(nS))
        Hbar_a = 0.5 * Nc * np.trace(Ya @ sum(Ydag[c] @ Ya @ Ydag[c] for c in range(nS)) + Yda @ sum(Ys[c] @ Yda @ Ys[c] for c in range(nS))).real
        H2_a = 0.5 * Nc * np.trace(Ya @ Yda @ Y2F + Yda @ Ya @ Y2F.conj()).real
        t465 = -2.0 * Y2S[idx, idx] * Sb_a - 1.0 * Hbar_a * Ya
        t466 = -0.75 * sum(Y2S[b, b] * (Ys[b] @ Ydag[b] @ Ya + Ya @ Ydag[b] @ Ys[b]) for b in range(nS))
        t467 = -1.5 * H2_a * Ya
        tot = t462 + t463 + t464 + t465 + t466 + t467
        pred = pred_Pb if tag == "R_Pb" else pred_P
        err = float(np.max(np.abs(tot - pred * Ya)))
        max_2l_err = max(max_2l_err, err)
        if tag in max_2l_err_by_tag:
            max_2l_err_by_tag[tag] = max(max_2l_err_by_tag[tag], err)
    assert max_2l_err < 1e-12, f"PG(2,2) 2-loop pure-Yukawa mismatch: {max_2l_err}"

    # Verify full 77x77 dense t462 on I_P as well (zero cross-entry contribution)
    idx_RP = next(i for i, t in enumerate(tags) if t[0] == "R_P")
    idx_IP = next(i for i, t in enumerate(tags) if t[0] == "I_P")
    t462_full_IP = np.zeros_like(Ys[0])
    for b in range(nS):
        Yba = Ydag[b] @ Ys[idx_IP]
        for c in range(nS):
            if np.any(Ys[c] @ Yba):
                t462_full_IP += 2.0 * (Ys[c] @ Yba @ (Ydag[c] @ Ys[b] - Ydag[b] @ Ys[c]))
    assert float(np.max(np.abs(t462_full_IP - 8.0 * y1s**2 * Ys[idx_IP]))) < 1e-13

    # Dense PG(2,2) PGJ 3-loop gauge contractions (lines 497, 499+500, 506, 507 flag-only, 509+514, 510)
    r_G = Nc * Nc - 1
    tr_flag = 0.0
    for a in range(nS):
        for b in range(nS):
            if (tags[a][1], tags[a][2]) == (tags[b][1], tags[b][2]):
                tr_flag += float(np.trace(Ydag[a] @ Ys[b] @ Ydag[a] @ Ys[b]).real)
    tr_flag *= Nc * CF / r_G
    tr_flag_expect = NF * (NF - d) * y2s**2
    tr_flag_err = abs(tr_flag - tr_flag_expect)
    assert tr_flag_err < 1e-13, f"Flag-only PGJ line 507 mismatch: {tr_flag} vs {tr_flag_expect}"
    tr_510 = sum(
        (Nc * float(np.trace(Ys[a] @ Ydag[b]).real)) * (Nc * CF * float(np.trace(Ydag[b] @ Ys[a]).real))
        for a in range(nS) for b in range(nS)
    ) / r_G
    tr_510_expect = 2.0 * Nc * NF * (2.0 * d * y1s**2 + (NF - d) * y2s**2)
    assert abs(tr_510 - tr_510_expect) / tr_510_expect < 1e-14

    # Dense PG(2,2) demonstration that R <-> I is NOT protected in the quartic sector:
    # (a) lambda_R sum_{e in P} (phi_e^R)^4 splits y1R and y1I at 2-loop Yukawa;
    # (b) even at lambda=0, the 1-loop quartic fermion box breaks R <-> I!
    lam_R_val = 0.1
    d_RP = (0.5 * (lam_R_val**2 / 6.0) * Ys[idx_RP]) - 2.0 * lam_R_val * (Ys[idx_RP] @ Ydag[idx_RP] @ Ys[idx_RP])
    rp_split_val = float(d_RP[tags[idx_RP][1], NF + tags[idx_RP][2]].real / y1)
    assert abs(rp_split_val - (lam_R_val**2 / 12.0 - 2.0 * lam_R_val * y1s)) < 1e-14
    def H_box(tup):
        return 0.25 * Nc * sum(float(np.trace(Ys[p[0]] @ Ydag[p[1]] @ Ys[p[2]] @ Ydag[p[3]]).real) for p in itertools.permutations(tup))
    box_3P1f = None
    box_2P2f = None
    for p1 in range(NF):
        for p2 in range(p1 + 1, NF):
            for l1 in range(NF):
                for l2 in range(l1 + 1, NF):
                    coords = [(p1, l1), (p1, l2), (p2, l2), (p2, l1)]
                    pats = [int(A2[p, l]) for p, l in coords]
                    if box_3P1f is None and sum(pats) == 1:
                        ps = [c for c in coords if A2[c] == 0]
                        fl = [c for c in coords if A2[c] == 1][0]
                        iR = [next(i for i, t in enumerate(tags) if t == ("R_P", *c)) for c in ps]
                        iI = [next(i for i, t in enumerate(tags) if t == ("I_P", *c)) for c in ps]
                        iF = next(i for i, t in enumerate(tags) if t == ("R_Pb", *fl))
                        box_3P1f = (H_box((*iR, iF)), H_box((*iI, iF)))
                    if box_2P2f is None and pats in ([0, 1, 0, 1], [1, 0, 1, 0]):
                        ps = [c for c in coords if A2[c] == 0]
                        fls = [c for c in coords if A2[c] == 1]
                        iR = [next(i for i, t in enumerate(tags) if t == ("R_P", *c)) for c in ps]
                        iI = [next(i for i, t in enumerate(tags) if t == ("I_P", *c)) for c in ps]
                        iF = [next(i for i, t in enumerate(tags) if t == ("R_Pb", *c)) for c in fls]
                        box_2P2f = (H_box((iR[0], iF[0], iR[1], iF[1])), H_box((iI[0], iF[0], iI[1], iF[1])))
    assert box_3P1f is not None and abs(box_3P1f[0]) > 1.0 and abs(box_3P1f[1]) < 1e-13
    assert box_2P2f is not None and abs(box_2P2f[0] + box_2P2f[1]) < 1e-13 and abs(box_2P2f[0] - box_2P2f[1]) > 1.0

    # SU(3) Gell-Mann check of H2t^a = 2 C_F Y_2(F) Y^a
    lams = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / math.sqrt(3.0),
    ]
    Ts = [np.block([[0.5 * L, np.zeros((3, 3))], [np.zeros((3, 3)), -0.5 * L.conj()]]) for L in lams]
    Yt = np.block([[np.zeros((3, 3)), np.eye(3)], [np.eye(3), np.zeros((3, 3))]])
    if mutate == "su3_h2t":
        H2t_m = sum(T.conj() @ Yt @ Yt.conj().T @ T.conj() @ Yt - Yt @ T @ Yt.conj().T @ Yt @ T for T in Ts)
    else:
        H2t_m = sum(T.conj() @ Yt @ Yt.conj().T @ T.conj() @ Yt + Yt @ T @ Yt.conj().T @ Yt @ T for T in Ts)
    h2t_err = float(np.max(np.abs(H2t_m - 2.0 * (4.0 / 3.0) * Yt)))
    assert h2t_err < 1e-13

    out["pg22_beta_y1_max_res"] = max_res
    out["pg22_stab_matrix_shape"] = list(Kmat.shape)
    out["pg22_stab_rank"] = rk
    out["pg22_stab_nullity"] = nullity
    out["pg22_stab_dim_G_F_stab"] = nullity - 1
    out["pg22_stab_min_nonzero_sv"] = float(sv[rk - 1])
    out["pg22_stab_null_sv"] = float(sv[rk])
    out["pg22_2loop_pure_yukawa_pred_P"] = pred_P
    out["pg22_2loop_pure_yukawa_pred_Pb"] = pred_Pb
    out["pg22_2loop_pure_yukawa_max_err"] = max_2l_err
    out["pg22_2loop_err_by_tag"] = max_2l_err_by_tag
    out["pg22_pgj_flag_only_val"] = tr_flag
    out["pg22_pgj_flag_only_err"] = tr_flag_err
    out["pg22_quartic_lambda_R_split_val"] = rp_split_val
    out["pg22_box_3P1f_RRR_vs_III"] = [box_3P1f[0], box_3P1f[1]]
    out["pg22_box_2P2f_RfRf_vs_IfIf"] = [box_2P2f[0], box_2P2f[1]]
    out["su3_h2t_err"] = h2t_err
    return out


# ---------------------------------------------------------------------------
# 3. 80-dps mpmath + Krawczyk Interval Certification of PG(2, q) and SO(N) FPs
# ---------------------------------------------------------------------------
def damped_newton_mp(f, x0, steps=60):
    mp.mp.dps = 80
    x = [mp.mpf(v) for v in x0]
    n = len(x)
    h = mp.mpf("1e-35")
    for _ in range(steps):
        fx = mp.matrix(f(*x))
        nrm = max(abs(fx[i]) for i in range(n))
        if nrm < mp.mpf("1e-72"):
            return x, nrm, True
        J = mp.matrix(n, n)
        for j in range(n):
            xp = list(x); xp[j] += h
            xm = list(x); xm[j] -= h
            fp = f(*xp); fm = f(*xm)
            for i in range(n):
                J[i, j] = (fp[i] - fm[i]) / (2 * h)
        dx = mp.lu_solve(J, fx)
        lam = mp.mpf(1)
        while lam > mp.mpf("1e-12"):
            xt = [x[i] - lam * dx[i] for i in range(n)]
            if all(v > 0 for v in xt):
                nt = max(abs(v) for v in f(*xt))
                if nt < nrm:
                    x = xt
                    break
            lam /= 2
        else:
            return x, nrm, False
    return x, max(abs(v) for v in f(*x)), False


def make_pg2_funcs(q: int, include_quartic: bool):
    NF = q * q + q + 1
    d = q * q
    Nc = (2 * NF - 1) // 11
    b0_f = Fraction(11 * Nc - 2 * NF, 3)
    CF_f = Fraction(Nc * Nc - 1, 2 * Nc)
    b1g_f = Fraction(34, 3) * Nc * Nc - (2 * CF_f + Fraction(10, 3) * Nc) * NF
    denom_f = NF * Nc + 2 * Nc * Nc + d * Nc + 2 * Nc + 2 * d
    r1_f = Fraction(3 * (Nc + 1) * (Nc * Nc - 1), Nc * denom_f)
    r2_f = Fraction(3 * (Nc * Nc - 1), denom_f)
    b1Y_f = NF * (2 * d * r1_f + (NF - d) * r2_f)
    b1tot_f = b1g_f + b1Y_f
    alpha_f = -b0_f / b1tot_f
    ag0_f = alpha_f * Nc

    def build_eval(lib):
        _NF = lib.mpf(NF); _d = lib.mpf(d); _Nc = lib.mpf(Nc)
        _b0 = lib.mpf(b0_f.numerator) / lib.mpf(b0_f.denominator)
        _CF = lib.mpf(CF_f.numerator) / lib.mpf(CF_f.denominator)
        _CG = _Nc
        _b1g = lib.mpf(b1g_f.numerator) / lib.mpf(b1g_f.denominator)
        _ag0 = lib.mpf(ag0_f.numerator) / lib.mpf(ag0_f.denominator)
        scale = _ag0 * _ag0

        def f_raw(*x):
            ag, a1, a2 = x[0], x[1], x[2]
            ah = x[3] if include_quartic else lib.mpf(0)
            gsq = ag / _Nc; y1sq = a1 / (2 * _Nc); y2sq = a2 / (2 * _Nc)
            Y2F = 2 * _d * y1sq + (_NF - _d) * y2sq
            bg = -2 * ag * (_b0 * gsq + _b1g * gsq * gsq + _NF * Y2F * gsq)
            c1_3 = (
                lib.mpf(2857) / 162 * _CG**3 * gsq**3
                - lib.mpf(1415) / 162 * _CG**2 * _NF * gsq**3
                + lib.mpf(79) / 162 * _CG * _NF**2 * gsq**3
                - lib.mpf(205) / 54 * _CG * _NF * _CF * gsq**3
                + lib.mpf(11) / 27 * _NF**2 * _CF * gsq**3
                + lib.mpf(1) / 3 * _NF * _CF**2 * gsq**3
                + 2 * _CG * _NF * Y2F * gsq**2
                + lib.mpf(1) / 2 * _NF * _CF * Y2F * gsq**2
                - lib.mpf(1) / 2 * _NF * Y2F * Y2F * gsq
                - lib.mpf(1) / 2 * _NF * (_NF - _d) * y2sq * y2sq * gsq
                - lib.mpf(7) / 6 * _Nc * _NF * (2 * _d * y1sq * y1sq + (_NF - _d) * y2sq * y2sq) * gsq
            )
            bg -= 6 * ag * c1_3
            bY1_1 = Y2F + 2 * _Nc * y1sq - 6 * _CF * gsq
            bY2_1 = Y2F + 2 * y2sq + 2 * _Nc * y2sq - 6 * _CF * gsq
            common_g = 8 * _CF * gsq * Y2F + gsq * gsq * (-3 * _CF * _CF + 2 * (-lib.mpf(97) / 6 * _CG + lib.mpf(5) / 3 * _NF) * _CF)
            common_y = -lib.mpf(1) / 4 * Y2F * Y2F - 3 * _Nc * (2 * _d * y1sq * y1sq + (_NF - _d) * y2sq * y2sq)
            bY1_2 = 8 * y1sq * y1sq + common_y - 3 * _Nc * y1sq * Y2F + common_g + 5 * _CF * (2 * _Nc * y1sq) * gsq
            bY2_2 = -2 * Y2F * y2sq + common_y - 6 * _Nc * y2sq * y2sq - 3 * _Nc * y2sq * Y2F + common_g + 16 * _CF * gsq * y2sq + 5 * _CF * (2 * _Nc * y2sq) * gsq
            if include_quartic:
                bY1_2 += -4 * (_NF / _Nc) * a1 * ah + 2 * ah * ah
                bY2_2 += -4 * (_NF / _Nc) * a2 * ah + 2 * ah * ah
                ah_eq = -2 * (_NF / _Nc) * ((_d * a1 * a1 + (_NF - _d) * a2 * a2) / _NF) + 4 * ah * ((_d * a1 + (_NF - _d) * a2) / _NF + 2 * ah)
                return (bg / scale, 2 * a1 * (bY1_1 + bY1_2) / scale, 2 * a2 * (bY2_1 + bY2_2) / scale, ah_eq / scale)
            return (bg / scale, 2 * a1 * (bY1_1 + bY1_2) / scale, 2 * a2 * (bY2_1 + bY2_2) / scale)

        def df_exact(*x):
            ag, a1, a2 = x[0], x[1], x[2]
            ah = x[3] if include_quartic else lib.mpf(0)
            gsq = ag / _Nc; y1sq = a1 / (2 * _Nc); y2sq = a2 / (2 * _Nc)
            Y2F = 2 * _d * y1sq + (_NF - _d) * y2sq
            # Use automatic differentiation via exact partial derivatives (compact, exact for interval arithmetic!)
            dY2_a1 = _d / _Nc; dY2_a2 = (_NF - _d) / (2 * _Nc)
            dg = 1 / _Nc; dy1 = 1 / (2 * _Nc); dy2 = 1 / (2 * _Nc)
            # bg = -2*ag*(b0*gsq + b1g*gsq^2 + NF*Y2F*gsq) - 6*ag*c1_3
            c3_g3 = (lib.mpf(2857)/162*_CG**3 - lib.mpf(1415)/162*_CG**2*_NF + lib.mpf(79)/162*_CG*_NF**2
                     - lib.mpf(205)/54*_CG*_NF*_CF + lib.mpf(11)/27*_NF**2*_CF + lib.mpf(1)/3*_NF*_CF**2)
            c3_yg2 = (2*_CG + lib.mpf(1)/2*_CF)*_NF
            c3_y2g = -lib.mpf(1)/2*_NF
            c3_y2f = -lib.mpf(1)/2*_NF*(_NF-_d)
            c3_sy2 = -lib.mpf(7)/6*_Nc*_NF
            S2 = 2*_d*y1sq*y1sq + (_NF-_d)*y2sq*y2sq
            dS2_a1 = 4*_d*y1sq*dy1; dS2_a2 = 2*(_NF-_d)*y2sq*dy2
            c1_3 = c3_g3*gsq**3 + c3_yg2*Y2F*gsq**2 + c3_y2g*Y2F**2*gsq + c3_y2f*y2sq**2*gsq + c3_sy2*S2*gsq
            dc1_ag = (3*c3_g3*gsq**2 + 2*c3_yg2*Y2F*gsq + c3_y2g*Y2F**2 + c3_y2f*y2sq**2 + c3_sy2*S2)*dg
            dc1_a1 = c3_yg2*dY2_a1*gsq**2 + (2*c3_y2g*Y2F*dY2_a1 + c3_sy2*dS2_a1)*gsq
            dc1_a2 = c3_yg2*dY2_a2*gsq**2 + (2*c3_y2g*Y2F*dY2_a2 + 2*c3_y2f*y2sq*dy2 + c3_sy2*dS2_a2)*gsq
            G_br = _b0*gsq + _b1g*gsq**2 + _NF*Y2F*gsq + 3*c1_3
            dbg_ag = -2*G_br - 2*ag*((_b0 + 2*_b1g*gsq + _NF*Y2F)*dg + 3*dc1_ag)
            dbg_a1 = -2*ag*(_NF*dY2_a1*gsq + 3*dc1_a1)
            dbg_a2 = -2*ag*(_NF*dY2_a2*gsq + 3*dc1_a2)

            cg_g2 = -3*_CF**2 + 2*(-lib.mpf(97)/6*_CG + lib.mpf(5)/3*_NF)*_CF
            common_g = 8*_CF*gsq*Y2F + cg_g2*gsq**2
            common_y = -lib.mpf(1)/4*Y2F**2 - 3*_Nc*S2
            F1 = Y2F + a1 - 6*_CF*gsq + 8*y1sq**2 + common_y - 3*_Nc*y1sq*Y2F + common_g + 5*_CF*a1*gsq
            F2 = Y2F + 2*y2sq + a2 - 6*_CF*gsq - 2*Y2F*y2sq + common_y - 6*_Nc*y2sq**2 - 3*_Nc*y2sq*Y2F + common_g + 16*_CF*gsq*y2sq + 5*_CF*a2*gsq
            if include_quartic:
                F1 += -4*(_NF/_Nc)*a1*ah + 2*ah**2
                F2 += -4*(_NF/_Nc)*a2*ah + 2*ah**2
            dF1_ag = (-6*_CF + 8*_CF*Y2F + 2*cg_g2*gsq + 5*_CF*a1)*dg
            dF1_a1 = dY2_a1 + 1 + 16*y1sq*dy1 - lib.mpf(1)/2*Y2F*dY2_a1 - 3*_Nc*dS2_a1 - 3*_Nc*(dy1*Y2F + y1sq*dY2_a1) + 8*_CF*gsq*dY2_a1 + 5*_CF*gsq + (-4*(_NF/_Nc)*ah if include_quartic else 0)
            dF1_a2 = dY2_a2 - lib.mpf(1)/2*Y2F*dY2_a2 - 3*_Nc*dS2_a2 - 3*_Nc*y1sq*dY2_a2 + 8*_CF*gsq*dY2_a2
            dF2_ag = (-6*_CF + 8*_CF*Y2F + 2*cg_g2*gsq + 16*_CF*y2sq + 5*_CF*a2)*dg
            dF2_a1 = dY2_a1 - 2*dY2_a1*y2sq - lib.mpf(1)/2*Y2F*dY2_a1 - 3*_Nc*dS2_a1 - 3*_Nc*y2sq*dY2_a1 + 8*_CF*gsq*dY2_a1
            dF2_a2 = dY2_a2 + 2*dy2 + 1 - 2*(dY2_a2*y2sq + Y2F*dy2) - lib.mpf(1)/2*Y2F*dY2_a2 - 3*_Nc*dS2_a2 - 12*_Nc*y2sq*dy2 - 3*_Nc*(dy2*Y2F + y2sq*dY2_a2) + 8*_CF*gsq*dY2_a2 + 16*_CF*gsq*dy2 + 5*_CF*gsq + (-4*(_NF/_Nc)*ah if include_quartic else 0)

            nn = 4 if include_quartic else 3
            J = lib.matrix(nn, nn)
            J[0, 0] = dbg_ag / scale; J[0, 1] = dbg_a1 / scale; J[0, 2] = dbg_a2 / scale
            J[1, 0] = 2*a1*dF1_ag / scale; J[1, 1] = (2*F1 + 2*a1*dF1_a1) / scale; J[1, 2] = 2*a1*dF1_a2 / scale
            J[2, 0] = 2*a2*dF2_ag / scale; J[2, 1] = 2*a2*dF2_a1 / scale; J[2, 2] = (2*F2 + 2*a2*dF2_a2) / scale
            if include_quartic:
                J[0, 3] = lib.mpf(0)
                J[1, 3] = 2*a1*(-4*(_NF/_Nc)*a1 + 4*ah) / scale
                J[2, 3] = 2*a2*(-4*(_NF/_Nc)*a2 + 4*ah) / scale
                J[3, 0] = lib.mpf(0)
                J[3, 1] = (-4*(_NF/_Nc)*(_d/_NF)*a1 + 4*ah*(_d/_NF)) / scale
                J[3, 2] = (-4*(_NF/_Nc)*((_NF-_d)/_NF)*a2 + 4*ah*((_NF-_d)/_NF)) / scale
                J[3, 3] = (4*((_d*a1 + (_NF-_d)*a2)/_NF) + 16*ah) / scale
            return J

        return f_raw, df_exact, _ag0

    return (NF, d, Nc, b0_f, b1g_f, b1Y_f, b1tot_f, alpha_f, ag0_f, r1_f, r2_f, build_eval)


def make_so_funcs(N: int, n: int):
    CV_f = Fraction(N - 1, 2)
    CA_f = Fraction(N - 2, 1)
    Nn = N * n
    b0_f = Fraction(11 * (N - 2) - 2 * n, 3)
    b1g_f = Fraction(34 * (N - 2) ** 2, 3) - (2 * CV_f + Fraction(10 * (N - 2), 3)) * n
    ry0_f = 6 * CV_f / (3 + Fraction(Nn, 2))
    a0_f = -b0_f / (b1g_f + n * ry0_f)
    ay0_f = ry0_f * a0_f

    def build_eval(lib):
        _CV = lib.mpf(CV_f.numerator) / lib.mpf(CV_f.denominator)
        _CA = lib.mpf(CA_f.numerator) / lib.mpf(CA_f.denominator)
        _n = lib.mpf(n); _Nn = lib.mpf(Nn)
        _b0 = lib.mpf(b0_f.numerator) / lib.mpf(b0_f.denominator)
        _b1g = lib.mpf(b1g_f.numerator) / lib.mpf(b1g_f.denominator)
        _a0 = lib.mpf(a0_f.numerator) / lib.mpf(a0_f.denominator)
        _ay0 = lib.mpf(ay0_f.numerator) / lib.mpf(ay0_f.denominator)
        sa = _a0 * _a0; sy = _ay0 * _ay0

        def f_raw(*x):
            a, ay, al = x
            c1_3 = (
                (lib.mpf(2857)/162*_CA**3 - lib.mpf(1415)/162*_CA**2*_n + lib.mpf(79)/162*_CA*_n**2
                 - lib.mpf(205)/54*_CA*_n*_CV + lib.mpf(11)/27*_n**2*_CV + lib.mpf(1)/3*_n*_CV**2) * a**3
                + (2*_CA*_n + lib.mpf(1)/2*_n*_CV) * ay * a**2
                - (_n + lib.mpf(7)/12*(lib.mpf(1)/2*_Nn*_n)) * ay**2 * a
            )
            bg = -2*a*(_b0*a + _b1g*a**2 + _n*ay*a + 3*c1_3)
            by1 = (3 + lib.mpf(1)/2*_Nn)*ay - 6*_CV*a
            by2 = (-lib.mpf(9)/4 - 3*_Nn)*ay**2 - 12*al*ay + 4*al**2 + (24 + lib.mpf(5)/2*_Nn)*_CV*a*ay + (-3*_CV**2 + (-lib.mpf(97)/3*_CA + lib.mpf(10)/3*_n)*_CV)*a**2
            by = 2*ay*(by1 + by2)
            bl = 20*al**2 + 2*_Nn*ay*al - lib.mpf(3)/2*_Nn*ay**2
            return (bg / sa, by / sy, bl / sy)

        def df_exact(*x):
            a, ay, al = x
            k3 = (lib.mpf(2857)/162*_CA**3 - lib.mpf(1415)/162*_CA**2*_n + lib.mpf(79)/162*_CA*_n**2
                  - lib.mpf(205)/54*_CA*_n*_CV + lib.mpf(11)/27*_n**2*_CV + lib.mpf(1)/3*_n*_CV**2)
            ky1 = (2*_CA*_n + lib.mpf(1)/2*_n*_CV)
            ky2 = -(_n + lib.mpf(7)/12*(lib.mpf(1)/2*_Nn*_n))
            c1_3 = k3*a**3 + ky1*ay*a**2 + ky2*ay**2*a
            G = _b0*a + _b1g*a**2 + _n*ay*a + 3*c1_3
            dbg_a = -2*G - 2*a*(_b0 + 2*_b1g*a + _n*ay + 3*(3*k3*a**2 + 2*ky1*ay*a + ky2*ay**2))
            dbg_y = -2*a*(_n*a + 3*(ky1*a**2 + 2*ky2*ay*a))
            kya = (24 + lib.mpf(5)/2*_Nn)*_CV
            kaa = -3*_CV**2 + (-lib.mpf(97)/3*_CA + lib.mpf(10)/3*_n)*_CV
            F = (3 + lib.mpf(1)/2*_Nn)*ay - 6*_CV*a + (-lib.mpf(9)/4 - 3*_Nn)*ay**2 - 12*al*ay + 4*al**2 + kya*a*ay + kaa*a**2
            dF_a = -6*_CV + kya*ay + 2*kaa*a
            dF_y = (3 + lib.mpf(1)/2*_Nn) + 2*(-lib.mpf(9)/4 - 3*_Nn)*ay - 12*al + kya*a
            dF_l = -12*ay + 8*al
            J = lib.matrix(3, 3)
            J[0, 0] = dbg_a / sa; J[0, 1] = dbg_y / sa; J[0, 2] = lib.mpf(0)
            J[1, 0] = 2*ay*dF_a / sy; J[1, 1] = (2*F + 2*ay*dF_y) / sy; J[1, 2] = 2*ay*dF_l / sy
            J[2, 0] = lib.mpf(0); J[2, 1] = (2*_Nn*al - 3*_Nn*ay) / sy; J[2, 2] = (40*al + 2*_Nn*ay) / sy
            return J

        return f_raw, df_exact, _a0, _ay0

    return b0_f, b1g_f, ry0_f, a0_f, ay0_f, build_eval


def run_certified_fixed_points(mutate: str | None = None) -> dict:
    mp.mp.dps = 80
    mp.iv.dps = 80
    # 1. Exact PG(2, q) 2-1-0 table
    pg2_210 = []
    for q in (7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 29, 31, 121):
        NF, d, Nc, b0_f, b1g_f, b1Y_f, b1tot_f, alpha_f, ag0_f, r1_f, r2_f, _ = make_pg2_funcs(q, False)
        assert b0_f < 0 and b1g_f < 0 and b1tot_f > 0 and alpha_f > 0
        pg2_210.append({
            "q": q, "NF": NF, "d": d, "nS": NF * NF + d * NF, "Nc": Nc,
            "b0": str(b0_f), "alpha_star_exact": str(alpha_f) if q <= 19 else f"{float(alpha_f):.12e}",
            "Nc_alpha_star": float(ag0_f),
            "y1sq_over_gsq": float(r1_f), "y2sq_over_gsq": float(r2_f),
            "eps": float(Fraction(NF, Nc) - Fraction(11, 2)),
        })

    # 2. Certified PG(2, q) exact 3-2-0 (q = 19, 25, 29, 31, 121)
    pg2_320 = []
    for q in (19, 25, 29, 31, 121):
        NF, d, Nc, b0_f, b1g_f, b1Y_f, b1tot_f, alpha_f, ag0_f, r1_f, r2_f, build_eval = make_pg2_funcs(q, False)
        f_mp, df_mp, ag0_mp = build_eval(mp)
        f_iv, df_iv, _ = build_eval(mp.iv)
        x0 = (ag0_mp, 2 * mp.mpf(r1_f.numerator) / r1_f.denominator * ag0_mp, 2 * mp.mpf(r2_f.numerator) / r2_f.denominator * ag0_mp)
        sol, res, ok = damped_newton_mp(f_mp, x0)
        assert ok and res < mp.mpf("1e-70")
        sol_chk = list(sol)
        if mutate == "krawczyk_fail" and q == 19:
            sol_chk[0] = sol_chk[0] + mp.mpf("1e-35")
        cert = kantorovich_certify(f_iv, df_iv, sol_chk, radius_str="1e-40")
        assert cert["certified"], f"Krawczyk certification failed for PG(2,{q}) 3-2-0"
        # Stability matrix in original beta_i units (multiply back by ag0^2)
        J_scaled = df_mp(*sol) * (ag0_mp * ag0_mp)
        evs = sorted(float(e.real) for e in mp.eig(J_scaled)[0])
        assert evs[0] < 0 and evs[1] > 0 and evs[2] > 0, f"Unexpected signs for PG(2,{q}) 3-2-0: {evs}"
        # Exact RG-time (ln mu) transverse R-I splitting exponent from simultaneous-swap F_R - F_I = (y1R^2 - y1I^2)*Q
        ag_s, a1_s, a2_s = sol[0], sol[1], sol[2]
        gsq_s = ag_s / Nc; y1s_s = a1_s / (2 * Nc); y2s_s = a2_s / (2 * Nc)
        CF_mp = (mp.mpf(Nc) * Nc - 1) / (2 * mp.mpf(Nc))
        Y2F_s = 2 * d * y1s_s + (NF - d) * y2s_s
        Q_eq_mp = 4 + 2 * Nc - 4 * Y2F_s - 12 * Nc * y1s_s - 3 * Nc * Y2F_s + 32 * CF_mp * gsq_s + 10 * Nc * CF_mp * gsq_s
        eig_RI_mp = (a1_s / Nc) * Q_eq_mp
        assert eig_RI_mp > 0
        # Cross-check by central finite difference on beta_{a1R} - beta_{a1I} at fixed (ag, a2)
        cg_g2_mp = -3 * CF_mp**2 + 2 * (-mp.mpf(97) / 6 * Nc + mp.mpf(5) / 3 * NF) * CF_mp
        def bRI_diff(aR, aI):
            r2 = aR / (2 * Nc); i2 = aI / (2 * Nc)
            Y2 = d * (r2 + i2) + (NF - d) * y2s_s
            S2y = d * (r2 * r2 + i2 * i2) + (NF - d) * y2s_s * y2s_s
            fr = (Y2 + 2*(r2-i2) + 2*Nc*r2 - 6*CF_mp*gsq_s + 8*r2*i2 - 2*Y2*(r2-i2) - Y2*Y2/4
                  - 6*Nc*r2*(r2-i2) - 3*Nc*S2y - 3*Nc*r2*Y2 + 16*CF_mp*gsq_s*(r2-i2) + 8*CF_mp*gsq_s*Y2 + 10*Nc*CF_mp*r2*gsq_s + cg_g2_mp*gsq_s*gsq_s)
            fi = (Y2 + 2*(i2-r2) + 2*Nc*i2 - 6*CF_mp*gsq_s + 8*r2*i2 - 2*Y2*(i2-r2) - Y2*Y2/4
                  - 6*Nc*i2*(i2-r2) - 3*Nc*S2y - 3*Nc*i2*Y2 + 16*CF_mp*gsq_s*(i2-r2) + 8*CF_mp*gsq_s*Y2 + 10*Nc*CF_mp*i2*gsq_s + cg_g2_mp*gsq_s*gsq_s)
            return 2 * aR * fr - 2 * aI * fi
        h_ri = mp.mpf("1e-25")
        eig_RI_fd = (bRI_diff(a1_s + h_ri, a1_s - h_ri) - bRI_diff(a1_s - h_ri, a1_s + h_ri)) / (4 * h_ri)
        assert abs(eig_RI_mp - eig_RI_fd) < mp.mpf("1e-45")
        pg2_320.append({
            "q": q, "NF": NF, "Nc": Nc, "eps": float(Fraction(NF, Nc) - Fraction(11, 2)),
            "ag_210": float(ag0_f), "ag_320": float(sol[0]), "a1_320": float(sol[1]), "a2_320": float(sol[2]),
            "a1_over_a2": float(sol[1] / sol[2]), "residual_80dps": float(res),
            "krawczyk": cert, "critical_exponents": evs,
            "ri_splitting_exponent_ln_mu": float(eig_RI_mp),
            "ri_splitting_Q_eq": float(Q_eq_mp),
        })

    # 3. Hybrid PG(2, q) 3-2-1 (explicitly marked as LS-leading single-trace ah* proxy!)
    pg2_321_hybrid = []
    for q in (11, 13, 16, 19, 23, 25, 29, 31, 121):
        NF, d, Nc, b0_f, b1g_f, b1Y_f, b1tot_f, alpha_f, ag0_f, r1_f, r2_f, build_eval = make_pg2_funcs(q, True)
        eps_mp = mp.mpf(NF) / Nc - mp.mpf(11) / 2
        f_mp, df_mp, ag0_mp = build_eval(mp)
        f_iv, df_iv, _ = build_eval(mp.iv)
        ah0 = (mp.sqrt(23) - 1) * eps_mp / 19
        x0 = (ag0_mp, 2 * mp.mpf(r1_f.numerator) / r1_f.denominator * ag0_mp, 2 * mp.mpf(r2_f.numerator) / r2_f.denominator * ag0_mp, ah0)
        sol, res, ok = damped_newton_mp(f_mp, x0)
        assert ok and res < mp.mpf("1e-70")
        cert = kantorovich_certify(f_iv, df_iv, sol, radius_str="1e-40")
        assert cert["certified"]
        J_scaled = df_mp(*sol) * (ag0_mp * ag0_mp)
        evs = sorted(float(e.real) for e in mp.eig(J_scaled)[0])
        assert evs[0] < 0 and all(e > 0 for e in evs[1:])
        pg2_321_hybrid.append({
            "q": q, "NF": NF, "Nc": Nc, "eps": float(eps_mp),
            "ag": float(sol[0]), "a1": float(sol[1]), "a2": float(sol[2]), "ah_LS_proxy": float(sol[3]),
            "a1_over_a2": float(sol[1] / sol[2]), "residual_80dps": float(res),
            "krawczyk": cert, "critical_exponents": evs,
        })

    # 4. Certified IR Banks-Zaks SO(N) 3-2-1: SO(13) n=60 (#3259), SO(5) n=16 (5+11), SO(5) n=15 (7+8), SO(101) n=544
    so_321 = []
    for label, N, n in [
        ("SO(13)_n60_3259", 13, 60),
        ("SO(5)_n16_5plus11", 5, 16),
        ("SO(5)_n15_7plus8", 5, 15),
        ("SO(101)_n544", 101, 544),
    ]:
        b0_f, b1g_f, ry0_f, a0_f, ay0_f, build_eval = make_so_funcs(N, n)
        f_mp, df_mp, a0_mp, ay0_mp = build_eval(mp)
        f_iv, df_iv, _, _ = build_eval(mp.iv)
        Nn = mp.mpf(N * n)
        t0 = (-2 * Nn + mp.sqrt(4 * Nn**2 + 120 * Nn)) / 40
        al0_mp = t0 * ay0_mp
        sol, res, ok = damped_newton_mp(f_mp, (a0_mp, ay0_mp, al0_mp))
        assert ok and res < mp.mpf("1e-70")
        cert = kantorovich_certify(f_iv, df_iv, sol, radius_str="1e-40")
        assert cert["certified"]
        so_321.append({
            "label": label, "N": N, "n": n,
            "b0": str(b0_f), "b1_g": str(b1g_f), "r_211": str(ry0_f),
            "alpha_211_exact": str(a0_f),
            "alpha_211": float(a0_mp), "alpha_321": float(sol[0]),
            "ay_321": float(sol[1]), "al_321": float(sol[2]),
            "t_pos_211": float(t0),
            "shift_pct": float((sol[0] - a0_mp) / a0_mp * 100),
            "residual_80dps": float(res),
            "krawczyk": cert,
        })

    # 5. Exact LS 3-2-0 ceiling check (eps_max between 0.030 and 0.035)
    ls_320_eps_checks = []
    for eps_str, expect_ok in [("0.025", True), ("0.030", True), ("0.035", False)]:
        e = mp.mpf(eps_str)
        def f_ls(*x):
            ag, ay = x
            bg = ag**2 * (mp.mpf(4)/3*e + (25+mp.mpf(26)/3*e)*ag - 2*(mp.mpf(11)/2+e)**2*ay
                          + (mp.mpf(701)/6+mp.mpf(53)/3*e-mp.mpf(112)/27*e**2)*ag**2
                          - mp.mpf(27)/8*(11+2*e)**2*ag*ay + mp.mpf(1)/4*(11+2*e)**2*(20+3*e)*ay**2)
            by = ay * ((13+2*e)*ay - 6*ag + (20*e-93)/6*ag**2 + (49+8*e)*ag*ay
                       - (mp.mpf(385)/8+mp.mpf(23)/2*e+e**2/2)*ay**2)
            return (bg / (e*e), by / (e*e))
        _, res_ls, ok_ls = damped_newton_mp(f_ls, (mp.mpf(26)/57*e, mp.mpf(4)/19*e))
        assert ok_ls == expect_ok
        ls_320_eps_checks.append({"eps": float(e), "exists_real_positive": ok_ls})

    return {
        "pg2_210": pg2_210,
        "pg2_320": pg2_320,
        "pg2_321_hybrid": pg2_321_hybrid,
        "so_321": so_321,
        "ls_320_eps_checks": ls_320_eps_checks,
    }


# ---------------------------------------------------------------------------
# 4. #3259 Complete Audit & Minimal SO(5) n=16 (5+11) Verification
# ---------------------------------------------------------------------------
def run_so_audits(mutate: str | None = None) -> dict:
    N, n = 13, 60
    vecs = []
    for k in range(15):
        x, y = 100.0, float(k)
        for vx, vy in ((x, y), (x - y, x + y), (-y, x), (-x - y, x - y)):
            r = math.hypot(vx, vy)
            vecs.append([vx / r, vy / r])
    V = np.array(vecs)
    ts = np.sort(np.arctan2(V[:, 1], V[:, 0]) % math.pi)
    so2_angles = []
    for i in range(n):
        phi = (ts[i] - ts[0]) % math.pi
        if np.max(np.abs(np.sort((ts + phi) % math.pi) - ts)) < 1e-12:
            so2_angles.append(float(phi * 180.0 / math.pi))
    o2_ref = sum(1 for i in range(n) if np.max(np.abs(np.sort((-ts + ts[i] + ts[0]) % math.pi) - ts)) < 1e-12)
    assert len(so2_angles) == 4 and o2_ref == 0
    # Compute exact finite stabilizer orders in (U(60) x SO(2))/Z_2 and (SU(60) x SO(2))/Z_2
    # directly by enumerating all rotations phi in [0, 2*pi) mapping the 60-line set onto itself,
    # constructing the signed permutation action U^T Y^a U (u_j^2 = eps_j), and checking det(U) = 1.
    cand_phis = []
    for k in range(n):
        for sgn in (1.0, -1.0):
            ang = (math.atan2(sgn * V[k, 1], sgn * V[k, 0]) - math.atan2(V[0, 1], V[0, 0])) % (2.0 * math.pi)
            if all(abs((a - ang) % (2.0 * math.pi)) > 1e-10 and abs((ang - a) % (2.0 * math.pi)) > 1e-10 for a in cand_phis):
                cand_phis.append(ang)
    cand_phis.sort()
    u_count = 0
    su_count = 0
    pi4_det_imag = False
    for phi in cand_phis:
        R = np.array([[math.cos(phi), -math.sin(phi)], [math.sin(phi), math.cos(phi)]])
        perm = []
        eps = []
        ok = True
        for j in range(n):
            dots = V @ (R @ V[j])
            best = int(np.argmax(np.abs(dots)))
            if abs(abs(dots[best]) - 1.0) > 1e-12:
                ok = False
                break
            perm.append(best)
            eps.append(1 if dots[best] > 0 else -1)
        if not ok or len(set(perm)) != n:
            continue
        seen = [False] * n
        sgn_p = 1
        for i in range(n):
            if not seen[i]:
                cyc = 0
                cur = i
                while not seen[cur]:
                    seen[cur] = True
                    cur = perm[cur]
                    cyc += 1
                if cyc % 2 == 0:
                    sgn_p = -sgn_p
        n_neg_eps = sum(1 for e in eps if e == -1)
        phase_factor = 1 if mutate == "so13_stab_order" else 1j
        det_base = sgn_p * (phase_factor ** n_neg_eps)
        u_count += 2 ** n
        if abs(det_base.imag) < 1e-12 and abs(abs(det_base.real) - 1.0) < 1e-12:
            su_count += 2 ** (n - 1)
        elif abs(phi - math.pi / 4.0) < 1e-9:
            pi4_det_imag = True
    assert ((-1) ** n) == 1  # (-I_60, I_2) lies in SU(60) x SO(2)
    stab_order_U60 = u_count // 2
    stab_order_SU60 = su_count // 2
    assert pi4_det_imag and stab_order_U60 == 2 ** 62 and stab_order_SU60 == 2 ** 60

    # Harmonics m = 2, 4, 6, 8, 10, 12
    harms = {str(m): float(abs(np.sum(np.exp(1j * m * ts)))) for m in (2, 4, 6, 8, 10, 12)}
    assert float(harms["2"]) < 1e-13 and float(harms["4"]) < 1e-13 and float(harms["6"]) < 1e-13 and float(harms["8"]) > 50.0

    # Diagonal real 120x120 non-symmetric stability matrix
    M_diag = np.zeros((2 * n, 2 * n))
    for i in range(n):
        vi = V[i]
        for j in range(n):
            vj = V[j]
            blk = N * (np.outer(vj, vi) + float(np.dot(vi, vj)) * np.eye(2))
            if i == j:
                blk += 6.0 * np.outer(vi, vi)
            M_diag[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = blk
    evs_d = np.linalg.eigvals(M_diag).real
    n_zero_d = int(np.sum(np.abs(evs_d) < 1e-10))
    assert n_zero_d == 58  # 1 SO(2) Goldstone + 57 exact moduli!
    # Off-diagonal non-Goldstone count
    n_neg = n_z = n_pos = 0
    for i in range(n):
        for j in range(i + 1, n):
            cc = float(np.dot(V[i], V[j]))
            for ev in (1.0 + 5.0 * cc, 1.0 - 5.0 * cc):
                if abs(ev) < 1e-12: n_z += 1
                elif ev < 0: n_neg += 1
                else: n_pos += 1
    assert (n_neg, n_z, n_pos) == (1320, 0, 2220)
    # 5x5 quartic stability matrix at t_pos and t_neg
    Nn = N * n
    t_pos = (-2 * Nn + math.sqrt(4 * Nn**2 + 120 * Nn)) / 40.0
    t_neg = (-2 * Nn - math.sqrt(4 * Nn**2 + 120 * Nn)) / 40.0
    l0, l1, l2, l3, l4 = sp.symbols("l0 l1 l2 l3 l4")
    def Lq(a, b, c, d_):
        return [l0, l1, l2, l3, l4][a + b + c + d_]
    idx_tuples = [(0, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 1), (0, 1, 1, 1), (1, 1, 1, 1)]
    betas = [
        sp.Rational(1, 8) * sum(Lq(a, b, e, f) * Lq(e, f, c, d_) for a, b, c, d_ in itertools.permutations(tup) for e in (0, 1) for f in (0, 1))
        + 2 * Nn * Lq(*tup)
        for tup in idx_tuples
    ]
    Jq = sp.Matrix([[sp.diff(b, v) for v in (l0, l1, l2, l3, l4)] for b in betas])
    ev_q_pos = sorted(float(e.real) for e in np.linalg.eigvals(np.array(Jq.subs({l0: 6 * t_pos, l1: 0, l2: 2 * t_pos, l3: 0, l4: 6 * t_pos}), dtype=float)))
    ev_q_neg = sorted(float(e.real) for e in np.linalg.eigvals(np.array(Jq.subs({l0: 6 * t_neg, l1: 0, l2: 2 * t_neg, l3: 0, l4: 6 * t_neg}), dtype=float)))
    assert all(e > 0 for e in ev_q_pos) and all(e < 0 for e in ev_q_neg)

    # Diagonal stabilizer rank (computed explicitly!)
    Dmat = np.zeros((2 * n, n + 1))
    for i in range(n):
        Dmat[2 * i, i] = 2.0 * V[i, 0]
        Dmat[2 * i + 1, i] = 2.0 * V[i, 1]
        Dmat[2 * i, n] = -V[i, 1]
        Dmat[2 * i + 1, n] = V[i, 0]
    sv_d = np.linalg.svd(Dmat, compute_uv=False)
    drk = int(np.sum(sv_d > 1e-12))
    assert drk == 61

    # 6. SO(5) n=16 (5+11) and n=15 (7+8) line-set stabilizers in O(2)/{+-I}
    phi5 = 0.0 if mutate == "so5_stab" else 0.07
    ts5 = sorted([(k * math.pi / 5.0) % math.pi for k in range(5)] + [(phi5 + k * math.pi / 11.0) % math.pi for k in range(11)])
    so2_s5 = sum(1 for i in range(16) if max(abs(a - b) for a, b in zip(sorted((t + ts5[i] - ts5[0]) % math.pi for t in ts5), ts5)) < 1e-12)
    o2_r5 = sum(1 for i in range(16) if max(abs(a - b) for a, b in zip(sorted((-t + ts5[i] + ts5[0]) % math.pi for t in ts5), ts5)) < 1e-12)
    assert so2_s5 == 1 and o2_r5 == 0
    h5 = {str(m): float(abs(sum(np.exp(1j * m * np.array(ts5))))) for m in (2, 4, 6, 8)}
    assert all(float(h5[str(m)]) < 1e-13 for m in (2, 4, 6, 8))
    min_acc5 = min(abs(abs(math.cos(ts5[i] - ts5[j])) - 0.2) for i in range(16) for j in range(i + 1, 16))
    assert min_acc5 > 0.01

    ts5_15 = sorted([(k * math.pi / 7.0) % math.pi for k in range(7)] + [(0.07 + k * math.pi / 8.0) % math.pi for k in range(8)])
    so2_s15 = sum(1 for i in range(15) if max(abs(a - b) for a, b in zip(sorted((t + ts5_15[i] - ts5_15[0]) % math.pi for t in ts5_15), ts5_15)) < 1e-12)
    o2_r15 = sum(1 for i in range(15) if max(abs(a - b) for a, b in zip(sorted((-t + ts5_15[i] + ts5_15[0]) % math.pi for t in ts5_15), ts5_15)) < 1e-12)
    assert so2_s15 == 1 and o2_r15 == 0
    h15 = {str(m): float(abs(sum(np.exp(1j * m * np.array(ts5_15))))) for m in (2, 4, 6, 8, 10, 12)}
    assert all(float(h15[str(m)]) < 1e-13 for m in (2, 4, 6, 8, 10, 12))
    min_acc15 = min(abs(abs(math.cos(ts5_15[i] - ts5_15[j])) - 0.2) for i in range(15) for j in range(i + 1, 15))
    assert min_acc15 > 0.008

    # Full SO(5) Banks-Zaks window (b0 > 0, b1_tot < 0): n = 8..16; n=16 uniquely minimizes b0 and alpha_*
    so5_window = []
    for nw in range(8, 17):
        b0w = Fraction(11 * 3 - 2 * nw, 3)
        b1gw = Fraction(34 * 9, 3) - (4 + 10) * nw
        rw = Fraction(12, 1) / (3 + Fraction(5 * nw, 2))
        b1tw = b1gw + nw * rw
        assert b0w > 0 and b1tw < 0
        so5_window.append({"n": nw, "b0": str(b0w), "b1_tot": float(b1tw), "alpha_211": float(-b0w / b1tw)})
    assert so5_window[-1]["n"] == 16
    assert all(so5_window[-1]["alpha_211"] < row["alpha_211"] for row in so5_window[:-1])
    assert all(Fraction(so5_window[-1]["b0"]) < Fraction(row["b0"]) for row in so5_window[:-1])

    # Explicit n=6 D_3 check in O(2)/{+-I} (generic union of two equilateral triangles)
    ts6 = sorted([(k * math.pi / 3.0) % math.pi for k in range(3)] + [(0.21 + k * math.pi / 3.0) % math.pi for k in range(3)])
    so2_s6 = sum(1 for i in range(6) if max(abs(a - b) for a, b in zip(sorted((t + ts6[i] - ts6[0]) % math.pi for t in ts6), ts6)) < 1e-12)
    o2_r6 = sum(1 for i in range(6) if max(abs(a - b) for a, b in zip(sorted((-t + ts6[i] + ts6[0]) % math.pi for t in ts6), ts6)) < 1e-12)
    assert so2_s6 == 3 and o2_r6 == 3

    # Explicit asymmetric n=7 line set with M2 = M4 = 0 certified at 80 dps:
    # w^7 + c w^4 + cbar w^3 + 1 = 0, c = 3/10 + 2i/5 (|c| = 1/2 < 1 => IVT gives 7 distinct unit-circle roots!)
    mp.mp.dps = 80
    c_7 = mp.mpc(mp.mpf(3) / 10, mp.mpf(0) if mutate == "n7_asym_stab" else mp.mpf(2) / 5)
    def f_psi7(psi):
        return mp.cos(mp.mpf(7) / 2 * psi) + (c_7 * mp.exp(mp.j * psi / 2)).real
    ts7_mp = []
    for k in range(7):
        a_e = mp.mpf(2 * k) * mp.pi / 7
        b_e = mp.mpf(2 * (k + 1)) * mp.pi / 7
        assert f_psi7(a_e) * f_psi7(b_e) < 0
        r_e = mp.findroot(f_psi7, (a_e, b_e), solver="anderson")
        assert a_e < r_e < b_e and abs(f_psi7(r_e)) < mp.mpf("1e-75")
        ts7_mp.append(r_e / 2)
    M2_7 = abs(sum(mp.exp(2j * t) for t in ts7_mp))
    M4_7 = abs(sum(mp.exp(4j * t) for t in ts7_mp))
    assert M2_7 < mp.mpf("1e-75") and M4_7 < mp.mpf("1e-75")
    ts7_f = sorted(float(t) % math.pi for t in ts7_mp)
    rot_gaps7 = [max(abs(a - b) for a, b in zip(sorted((t + ts7_f[i] - ts7_f[0]) % math.pi for t in ts7_f), ts7_f)) for i in range(1, 7)]
    ref_gaps7 = [max(abs(a - b) for a, b in zip(sorted((-t + ts7_f[i] + ts7_f[0]) % math.pi for t in ts7_f), ts7_f)) for i in range(7)]
    so2_s7 = 1 + sum(1 for g in rot_gaps7 if g < 1e-6)
    o2_r7 = sum(1 for g in ref_gaps7 if g < 1e-6)
    assert so2_s7 == 1 and o2_r7 == 0, f"7-line set not asymmetric in O(2)/{{+-I}}: rot={so2_s7}, ref={o2_r7}"
    Jmom7 = np.array([-2 * np.sin(2 * np.array(ts7_f)), 2 * np.cos(2 * np.array(ts7_f)), -4 * np.sin(4 * np.array(ts7_f)), 4 * np.cos(4 * np.array(ts7_f))])
    jmom7_sv = [float(x) for x in np.linalg.svd(Jmom7, compute_uv=False)]
    assert jmom7_sv[-1] > 1.0

    # Corrected full (2n+6) x (2n+6) analytic Jacobian verification (incl. scalar-leg delta Y_2^{ab}(S)
    # in quartic rows AND (2t-2)*alpha_y angular c2/s2 derivatives), cross-checked directly against 50-dps
    # mpmath central finite differences of the FULL nonlinear system + explicit (n+10) independent equations
    # + nonsingularity of all corrected transverse blocks!
    def make_so_full_eval(N_val: int, n_val: int, a_mp, ay_mp, three_loop: bool):
        CV = mp.mpf(N_val - 1) / 2; CA = mp.mpf(N_val - 2)
        b0 = (11 * CA - 2 * n_val) / 3
        b1g = mp.mpf(34) / 3 * CA**2 - (2 * CV + mp.mpf(10) / 3 * CA) * n_val
        kaa = -3 * CV**2 + (-mp.mpf(97) / 3 * CA + mp.mpf(10) / 3 * n_val) * CV
        def eval_mp(u):
            rs = u[:n_val]; ths = u[n_val : 2 * n_val]
            tt, c2v, s2v, d4v, d4tv, gg = u[2 * n_val :]
            a = gg * a_mp
            y2 = [r * r * ay_mp for r in rs]
            y4 = [v * v for v in y2]
            cs = [mp.cos(th) for th in ths]; sn = [mp.sin(th) for th in ths]
            S00 = sum(y2[j] * cs[j] * cs[j] for j in range(n_val))
            S01 = sum(y2[j] * cs[j] * sn[j] for j in range(n_val))
            S11 = sum(y2[j] * sn[j] * sn[j] for j in range(n_val))
            H00 = sum(y4[j] * cs[j] * cs[j] for j in range(n_val))
            H01 = sum(y4[j] * cs[j] * sn[j] for j in range(n_val))
            H11 = sum(y4[j] * sn[j] * sn[j] for j in range(n_val))
            lv = [
                (6 * tt + 2 * c2v + d4v) * ay_mp,
                (s2v + d4tv) * ay_mp,
                (2 * tt - d4v) * ay_mp,
                (s2v - d4tv) * ay_mp,
                (6 * tt - 2 * c2v + d4v) * ay_mp,
            ]
            mult3 = (1, 3, 3, 1)
            Lam00 = sum(mult3[s] * lv[s] * lv[s] for s in range(4)) / 6
            Lam01 = sum(mult3[s] * lv[s] * lv[s + 1] for s in range(4)) / 6
            Lam11 = sum(mult3[s] * lv[s + 1] * lv[s + 1] for s in range(4)) / 6
            b_rad, b_tan = [], []
            for i in range(n_val):
                vx, vy = cs[i], sn[i]; ex, ey = -vy, vx
                loc = 3 * y2[i] - 6 * CV * a - mp.mpf(9) / 4 * y4[i] + 24 * CV * a * y2[i] + kaa * a * a
                S2vx = S00 * vx + S01 * vy; S2vy = S01 * vx + S11 * vy
                H2vx = H00 * vx + H01 * vy; H2vy = H01 * vx + H11 * vy
                viS2vi = vx * S2vx + vy * S2vy
                lv3x = lv[0]*vx**3 + 3*lv[1]*vx**2*vy + 3*lv[2]*vx*vy**2 + lv[3]*vy**3
                lv3y = lv[1]*vx**3 + 3*lv[2]*vx**2*vy + 3*lv[3]*vx*vy**2 + lv[4]*vy**3
                Lm2x = Lam00 * vx + Lam01 * vy; Lm2y = Lam01 * vx + Lam11 * vy
                cs2 = N_val * (1 - 2 * y2[i] + 5 * CV * a)
                Bx = (loc - mp.mpf(3)/2*N_val*viS2vi*y2[i])*vx + cs2*S2vx - mp.mpf(5)/2*N_val*H2vx - 2*y2[i]*lv3x + mp.mpf(1)/2*Lm2x
                By = (loc - mp.mpf(3)/2*N_val*viS2vi*y2[i])*vy + cs2*S2vy - mp.mpf(5)/2*N_val*H2vy - 2*y2[i]*lv3y + mp.mpf(1)/2*Lm2y
                b_rad.append((Bx * vx + By * vy) / ay_mp)
                b_tan.append((Bx * ex + By * ey) / ay_mp)
            S_mat = ((S00, S01), (S01, S11))
            def Lf(p, q_, r_, s_): return lv[p + q_ + r_ + s_]
            b_raw = []
            for tup in ((0,0,0,0), (0,0,0,1), (0,0,1,1), (0,1,1,1), (1,1,1,1)):
                lam2_t = sum(
                    Lf(p,q_,e_,f_)*Lf(e_,f_,r_,s_)
                    for p,q_,r_,s_ in itertools.permutations(tup)
                    for e_ in (0,1) for f_ in (0,1)
                ) / 8
                H_t = 24 * N_val * sum(y4[j] * (cs[j] if tup[0]==0 else sn[j]) * (cs[j] if tup[1]==0 else sn[j]) * (cs[j] if tup[2]==0 else sn[j]) * (cs[j] if tup[3]==0 else sn[j]) for j in range(n_val))
                Y_t = 0
                for pos in range(4):
                    for f_ in (0, 1):
                        tm = list(tup); tm[pos] = f_
                        Y_t += N_val * S_mat[tup[pos]][f_] * Lf(*tm)
                b_raw.append((lam2_t - H_t + Y_t) / (ay_mp * ay_mp))
            b_t = (b_raw[0] + 2*b_raw[2] + b_raw[4]) / 16
            b_c2 = (b_raw[0] - b_raw[4]) / 8
            b_s2 = (b_raw[1] + b_raw[3]) / 4
            b_d4 = (b_raw[0] - 6*b_raw[2] + b_raw[4]) / 16
            b_d4t = (b_raw[1] - b_raw[3]) / 4
            trY2 = N_val * sum(y2); trY4 = N_val * sum(y4)
            trS2sq = N_val * N_val * (S00*S00 + 2*S01*S01 + S11*S11)
            if three_loop:
                c1_3 = (
                    (mp.mpf(2857)/162*CA**3 - mp.mpf(1415)/162*CA**2*n_val + mp.mpf(79)/162*CA*n_val**2
                     - mp.mpf(205)/54*CA*n_val*CV + mp.mpf(11)/27*n_val**2*CV + mp.mpf(1)/3*n_val*CV**2)*a**3
                    + (2*CA + mp.mpf(1)/2*CV)*(trY2/N_val)*a**2
                    - (trY4/N_val)*a - mp.mpf(7)/12*(trS2sq/N_val)*a
                )
            else:
                c1_3 = mp.mpf(0)
            bg = -2*a*(b0*a + b1g*a**2 + (trY2/N_val)*a + 3*c1_3) / (a_mp * a_mp)
            return b_rad + b_tan + [b_t, b_c2, b_s2, b_d4, b_d4t, bg]
        return eval_mp

    def analytic_full_rank(N_val: int, n_val: int, ts_in: list[float], ts_mp_in: list | None, three_loop: bool) -> dict:
        mp.mp.dps = 50
        CV = mp.mpf(N_val - 1) / 2; CA = mp.mpf(N_val - 2); Nn_m = mp.mpf(N_val * n_val)
        b0 = (11 * CA - 2 * n_val) / 3
        b1g = mp.mpf(34) / 3 * CA**2 - (2 * CV + mp.mpf(10) / 3 * CA) * n_val
        ry0 = 6 * CV / (3 + Nn_m / 2); a0 = -b0 / (b1g + n_val * ry0); ay0 = ry0 * a0
        t0 = (-2 * Nn_m + mp.sqrt(4 * Nn_m**2 + 120 * Nn_m)) / 40
        def f3(a, ay, al):
            c1_3 = (
                ((mp.mpf(2857)/162*CA**3 - mp.mpf(1415)/162*CA**2*n_val + mp.mpf(79)/162*CA*n_val**2
                  - mp.mpf(205)/54*CA*n_val*CV + mp.mpf(11)/27*n_val**2*CV + mp.mpf(1)/3*n_val*CV**2)*a**3
                 + (2*CA*n_val + mp.mpf(1)/2*n_val*CV)*ay*a**2 - (n_val + mp.mpf(7)/12*(mp.mpf(1)/2*Nn_m*n_val))*ay**2*a)
                if three_loop else mp.mpf(0)
            )
            bg = -2*a*(b0*a + b1g*a**2 + n_val*ay*a + 3*c1_3)
            by1 = (3 + mp.mpf(1)/2*Nn_m)*ay - 6*CV*a
            by2 = (-mp.mpf(9)/4 - 3*Nn_m)*ay**2 - 12*al*ay + 4*al**2 + (24 + mp.mpf(5)/2*Nn_m)*CV*a*ay + (-3*CV**2 + (-mp.mpf(97)/3*CA + mp.mpf(10)/3*n_val)*CV)*a**2
            bl = 20*al**2 + 2*Nn_m*ay*al - mp.mpf(3)/2*Nn_m*ay**2
            return (bg, 2*ay*(by1 + by2), bl)
        a_mp, ay_mp, al_mp = mp.findroot(f3, (a0, ay0, t0 * ay0))
        t_mp = al_mp / ay_mp
        a_s, ay_s, t_s = float(a_mp), float(ay_mp), float(t_mp)
        cv_f, ca_f, Nn_f = float(CV), float(CA), float(Nn_m)
        ts_arr = np.array(ts_in, dtype=float)
        c2t, s2t = np.cos(2 * ts_arr), np.sin(2 * ts_arr)
        c4t, s4t = np.cos(4 * ts_arr), np.sin(4 * ts_arr)
        m_dim = 2 * n_val + 6
        J = np.zeros((m_dim, m_dim))
        i_t, i_c2, i_s2, i_d4, i_d4t, i_g = range(2 * n_val, 2 * n_val + 6)
        coef_loc = 6 - 9 * ay_s + 48 * cv_f * a_s - 3.5 * Nn_f * ay_s - 24 * t_s * ay_s
        c_S2 = N_val * (1 - 2 * ay_s + 5 * cv_f * a_s)
        c_vS2v = -1.5 * N_val * ay_s
        c_H2 = -2.5 * N_val * ay_s
        kaa = -3 * cv_f**2 + (-97 / 3 * ca_f + 10 / 3 * n_val) * cv_f
        s2_ang_coef = (2 * t_s + 2) if mutate == "t4_jac_s2_sign" else (2 * t_s - 2)
        for i in range(n_val):
            J[i, i] += coef_loc
            for j in range(n_val):
                J[i, j] += (c_S2 + c_vS2v) * (1.0 + c2t[i] * c2t[j] + s2t[i] * s2t[j]) + c_H2 * (2.0 + 2 * c2t[i] * c2t[j] + 2 * s2t[i] * s2t[j])
                J[i, n_val + j] += (c_S2 + c_vS2v) * (-c2t[i] * s2t[j] + s2t[i] * c2t[j]) + c_H2 * (-c2t[i] * s2t[j] + s2t[i] * c2t[j])
                J[n_val + i, j] += c_S2 * (-s2t[i] * c2t[j] + c2t[i] * s2t[j]) + c_H2 * (-2 * s2t[i] * c2t[j] + 2 * c2t[i] * s2t[j])
                J[n_val + i, n_val + j] += (c_S2 + c_H2) * (s2t[i] * s2t[j] + c2t[i] * c2t[j])
            J[i, i_t] = (-12 + 8 * t_s) * ay_s
            J[i, i_c2] = (2 * t_s - 4) * ay_s * c2t[i]
            J[i, i_s2] = (2 * t_s - 4) * ay_s * s2t[i]
            J[i, i_d4] = -2 * ay_s * c4t[i]
            J[i, i_d4t] = -2 * ay_s * s4t[i]
            J[n_val + i, i_c2] = s2_ang_coef * ay_s * (-s2t[i])
            J[n_val + i, i_s2] = s2_ang_coef * ay_s * c2t[i]
            J[n_val + i, i_d4] = 2 * ay_s * s4t[i]
            J[n_val + i, i_d4t] = -2 * ay_s * c4t[i]
            J[i, i_g] = (-6 * cv_f + 24 * cv_f * ay_s + 2 * kaa * a_s + 2.5 * Nn_f * cv_f * ay_s) * a_s / ay_s
        J[2 * n_val, i_t] = 40 * t_s + 2 * Nn_f
        J[2 * n_val + 1, i_c2] = Nn_f + 18 * t_s
        J[2 * n_val + 2, i_s2] = Nn_f + 18 * t_s
        J[2 * n_val + 3, i_d4] = Nn_f + 12 * t_s
        J[2 * n_val + 4, i_d4t] = Nn_f + 12 * t_s
        leg_t = 0.0 if mutate == "t4_jac_leg_omitted" else t_s
        for j in range(n_val):
            J[2 * n_val, j] = -6 * N_val + 4 * N_val * leg_t
            J[2 * n_val + 1, j] = (-12 * N_val + 6 * N_val * leg_t) * c2t[j]
            J[2 * n_val + 1, n_val + j] = (6 * N_val - 6 * N_val * leg_t) * s2t[j]
            J[2 * n_val + 2, j] = (-12 * N_val + 6 * N_val * leg_t) * s2t[j]
            J[2 * n_val + 2, n_val + j] = (-6 * N_val + 6 * N_val * leg_t) * c2t[j]
            J[2 * n_val + 3, j] = -6 * N_val * c4t[j];  J[2 * n_val + 3, n_val + j] = 6 * N_val * s4t[j]
            J[2 * n_val + 4, j] = -6 * N_val * s4t[j];  J[2 * n_val + 4, n_val + j] = -6 * N_val * c4t[j]
        k3 = (2857/162*ca_f**3 - 1415/162*ca_f**2*n_val + 79/162*ca_f*n_val**2 - 205/54*ca_f*n_val*cv_f + 11/27*n_val**2*cv_f + 1/3*n_val*cv_f**2) if three_loop else 0.0
        ky1 = (2 * ca_f + 0.5 * cv_f) if three_loop else 0.0
        ky2 = -(1.0 + 7.0 / 24.0 * Nn_f) if three_loop else 0.0
        G = float(b0) * a_s + float(b1g) * a_s**2 + n_val * ay_s * a_s + 3 * (k3 * a_s**3 + ky1 * n_val * ay_s * a_s**2 + ky2 * n_val * ay_s**2 * a_s)
        J[2 * n_val + 5, i_g] = (-2 * G - 2 * a_s * (float(b0) + 2 * float(b1g) * a_s + n_val * ay_s + 3 * (3 * k3 * a_s**2 + 2 * ky1 * n_val * ay_s * a_s + ky2 * n_val * ay_s**2))) / a_s
        for j in range(n_val):
            J[2 * n_val + 5, j] = -2 * a_s * (2 * ay_s * a_s + 3 * (2 * ky1 * ay_s * a_s**2 + 4 * ky2 * ay_s**2 * a_s)) / (a_s * a_s)

        # Cross-check analytic Jacobian directly against 50-dps mpmath central finite differences!
        max_fd_err = 0.0
        if ts_mp_in is not None:
            eval_mp = make_so_full_eval(N_val, n_val, a_mp, ay_mp, three_loop)
            u0 = [mp.mpf(1)] * n_val + ts_mp_in + [t_mp, mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(1)]
            f0 = eval_mp(u0)
            assert max(float(abs(v)) for v in f0) < 1e-40
            cols_chk = list(range(m_dim)) if n_val <= 16 else [0, 1, 17, n_val, n_val + 1, n_val + 17, 2 * n_val, 2 * n_val + 1, 2 * n_val + 2, 2 * n_val + 3, 2 * n_val + 4, 2 * n_val + 5]
            h_fd = mp.mpf("1e-20")
            for j in cols_chk:
                up = list(u0); up[j] += h_fd
                um = list(u0); um[j] -= h_fd
                fp = eval_mp(up); fm = eval_mp(um)
                for i in range(m_dim):
                    fd = float((fp[i] - fm[i]) / (2 * h_fd))
                    err = abs(J[i, j] - fd)
                    if err > max_fd_err:
                        max_fd_err = err
            assert max_fd_err < 1e-12, f"Analytic vs 50-dps FD Jacobian mismatch: {max_fd_err}"

        sv = np.linalg.svd(J, compute_uv=False)
        exp_rk = n_val + 10
        rk = int(np.sum(sv > 1e-9))
        assert rk == exp_rk and sv[exp_rk] < 1e-12, f"Unexpected rank {rk} != {exp_rk} (sv gap: {sv[exp_rk-1]:.2e} vs {sv[exp_rk]:.2e})"

        # Explicit (n+10) independent equations submatrix (n rad + 4 pivoted transv + 5 quartic + 1 gauge)
        T_mat = np.column_stack([-s2t, c2t, -s4t, c4t])
        best_idx, best_tsv = None, 0.0
        for idxs in itertools.islice(itertools.combinations(range(n_val), 4), 200):
            smin = float(np.linalg.svd(T_mat[list(idxs), :], compute_uv=False)[-1])
            if smin > best_tsv:
                best_tsv = smin; best_idx = list(idxs)
        ind_rows = list(range(n_val)) + [n_val + k for k in best_idx] + list(range(2 * n_val, 2 * n_val + 6))
        sv_ind = np.linalg.svd(J[ind_rows, :], compute_uv=False)
        assert float(sv_ind[-1]) > 1e-9

        # Corrected transverse block nonsingularity checks
        M_sp2 = np.array([
            [coef_loc + (c_S2 + c_vS2v) * (n_val / 2) + c_H2 * n_val, 0.5 * (c_S2 + c_vS2v + c_H2), (2 * t_s - 4) * ay_s],
            [c_S2 * (n_val / 2) + c_H2 * n_val, 0.5 * (c_S2 + c_H2), (2 * t_s - 2) * ay_s],
            [(-12 * N_val + 6 * N_val * t_s) * (n_val / 2), (-6 * N_val + 6 * N_val * t_s) * 0.5, Nn_f + 18 * t_s],
        ])
        M_sp0 = np.array([
            [coef_loc + n_val * (c_S2 + c_vS2v + 2 * c_H2), (-12 + 8 * t_s) * ay_s, J[0, i_g]],
            [n_val * (-6 * N_val + 4 * N_val * t_s), 40 * t_s + 2 * Nn_f, 0.0],
            [n_val * J[2 * n_val + 5, 0], 0.0, J[2 * n_val + 5, i_g]],
        ])
        sp2_det = float(np.linalg.det(M_sp2)); sp0_det = float(np.linalg.det(M_sp0))
        sp2_sv = float(np.linalg.svd(M_sp2, compute_uv=False)[-1])
        sp0_sv = float(np.linalg.svd(M_sp0, compute_uv=False)[-1])
        assert abs(coef_loc) > 1.0 and abs(Nn_f + 12 * t_s) > 1.0 and sp2_sv > 1e-3 and sp0_sv > 1e-2
        return {
            "dim": m_dim, "rank": rk, "nullity": m_dim - rk, "moduli_dim": m_dim - rk - 1,
            "min_nz_sv": float(sv[exp_rk - 1]), "max_z_sv": float(sv[exp_rk]),
            "max_fd_err": max_fd_err, "ind_4_transv": best_idx, "ind_T4_min_sv": best_tsv,
            "ind_rows_min_sv": float(sv_ind[-1]),
            "c_loc": coef_loc, "sp4_diag": Nn_f + 12 * t_s,
            "sp2_det": sp2_det, "sp2_min_sv": sp2_sv, "sp0_det": sp0_det, "sp0_min_sv": sp0_sv,
        }

    mp.mp.dps = 50
    ts13_mp = sorted([mp.atan2(mp.mpf(vy), mp.mpf(vx)) % mp.pi for k in range(15) for x, y in [(100, k)] for vx, vy in ((x, y), (x - y, x + y), (-y, x), (-x - y, x - y))])
    ts5_16_mp = sorted([(k * mp.pi / 5) % mp.pi for k in range(5)] + [(mp.mpf("0.07") + k * mp.pi / 11) % mp.pi for k in range(11)])
    ts5_15_mp = sorted([(k * mp.pi / 7) % mp.pi for k in range(7)] + [(mp.mpf("0.07") + k * mp.pi / 8) % mp.pi for k in range(8)])
    full_jac_checks = {
        "SO13_n60_221": analytic_full_rank(13, 60, list(ts), ts13_mp, False),
        "SO13_n60_321": analytic_full_rank(13, 60, list(ts), ts13_mp, True),
        "SO5_n16_221": analytic_full_rank(5, 16, ts5, ts5_16_mp, False),
        "SO5_n16_321": analytic_full_rank(5, 16, ts5, ts5_16_mp, True),
        "SO5_n15_221": analytic_full_rank(5, 15, ts5_15, ts5_15_mp, False),
        "SO5_n15_321": analytic_full_rank(5, 15, ts5_15, ts5_15_mp, True),
    }
    # Transverse block nonsingularity for SO(101) n=544 [3-2-1]
    _, _, _, a0_101, ay0_101, build_101 = make_so_funcs(101, 544)
    mp.mp.dps = 50
    f101, _, a101_0, ay101_0 = build_101(mp)
    Nn101 = mp.mpf(101 * 544)
    t101_0 = (-2 * Nn101 + mp.sqrt(4 * Nn101**2 + 120 * Nn101)) / 40
    s101 = mp.findroot(f101, (a101_0, ay101_0, t101_0 * ay101_0))
    a101_f, ay101_f, t101_f = float(s101[0]), float(s101[1]), float(s101[2] / s101[1])
    CV1, CA1, N1, n1, Nn1 = 50.0, 99.0, 101.0, 544.0, 101.0 * 544.0
    cl1 = 6 - 9*ay101_f + 48*CV1*a101_f - 3.5*Nn1*ay101_f - 24*t101_f*ay101_f
    cS1 = N1*(1 - 2*ay101_f + 5*CV1*a101_f); cv1 = -1.5*N1*ay101_f; cH1 = -2.5*N1*ay101_f
    M2_101 = np.array([
        [cl1 + (cS1+cv1)*(n1/2) + cH1*n1, 0.5*(cS1+cv1+cH1), (2*t101_f-4)*ay101_f],
        [cS1*(n1/2) + cH1*n1, 0.5*(cS1+cH1), (2*t101_f-2)*ay101_f],
        [(-12*N1+6*N1*t101_f)*(n1/2), (-6*N1+6*N1*t101_f)*0.5, Nn1+18*t101_f],
    ])
    b0_1 = (11*CA1-2*n1)/3; b1g_1 = 34/3*CA1**2-(2*CV1+10/3*CA1)*n1
    kaa_1 = -3*CV1**2+(-97/3*CA1+10/3*n1)*CV1
    k3_1 = 2857/162*CA1**3-1415/162*CA1**2*n1+79/162*CA1*n1**2-205/54*CA1*n1*CV1+11/27*n1**2*CV1+1/3*n1*CV1**2
    ky1_1 = 2*CA1+0.5*CV1; ky2_1 = -(1+7/24*Nn1)
    G_1 = b0_1*a101_f+b1g_1*a101_f**2+n1*ay101_f*a101_f+3*(k3_1*a101_f**3+ky1_1*n1*ay101_f*a101_f**2+ky2_1*n1*ay101_f**2*a101_f)
    Jbg_1 = (-2*G_1-2*a101_f*(b0_1+2*b1g_1*a101_f+n1*ay101_f+3*(3*k3_1*a101_f**2+2*ky1_1*n1*ay101_f*a101_f+ky2_1*n1*ay101_f**2)))/a101_f
    Jbj_1 = -2*a101_f*(2*ay101_f*a101_f+3*(2*ky1_1*ay101_f*a101_f**2+4*ky2_1*ay101_f**2*a101_f))/(a101_f*a101_f)
    Jig_1 = (-6*CV1+24*CV1*ay101_f+2*kaa_1*a101_f+2.5*Nn1*CV1*ay101_f)*a101_f/ay101_f
    M0_101 = np.array([
        [cl1+n1*(cS1+cv1+2*cH1), (-12+8*t101_f)*ay101_f, Jig_1],
        [n1*(-6*N1+4*N1*t101_f), 40*t101_f+2*Nn1, 0.0],
        [n1*Jbj_1, 0.0, Jbg_1],
    ])
    full_jac_checks["SO101_n544_321_blocks"] = {
        "c_loc": cl1, "sp4_diag": Nn1 + 12 * t101_f,
        "sp2_det": float(np.linalg.det(M2_101)), "sp2_min_sv": float(np.linalg.svd(M2_101, compute_uv=False)[-1]),
        "sp0_det": float(np.linalg.det(M0_101)), "sp0_min_sv": float(np.linalg.svd(M0_101, compute_uv=False)[-1]),
    }
    assert full_jac_checks["SO101_n544_321_blocks"]["sp2_min_sv"] > 1e-3 and full_jac_checks["SO101_n544_321_blocks"]["sp0_min_sv"] > 1e-2

    return {
        "so13_stab_so2_line_angles_deg": [round(x, 6) for x in so2_angles],
        "so13_stab_o2_reflections": o2_ref,
        "so13_stab_order_U60xSO2_mod_Z2": stab_order_U60,
        "so13_stab_order_SU60xSO2_mod_Z2": stab_order_SU60,
        "so13_diag_stab_rank": drk,
        "so13_total_stab_rank": drk + n * (n - 1),
        "so13_harmonics": harms,
        "so13_diag_zero_modes": n_zero_d,
        "so13_diag_moduli_dim": n_zero_d - 1,
        "so13_diag_spin2_pair_exact": [
            float((6 + Nn - math.sqrt((6 + Nn) ** 2 - 12 * Nn)) / 2),
            float((6 + Nn + math.sqrt((6 + Nn) ** 2 - 12 * Nn)) / 2),
        ],
        "so13_offdiag_counts": {"neg": n_neg, "zero": n_z, "pos": n_pos},
        "so13_quartic_t_pos": t_pos,
        "so13_quartic_t_neg": t_neg,
        "so13_quartic_evals_t_pos": ev_q_pos,
        "so13_quartic_evals_t_neg": ev_q_neg,
        "so5_5plus11_so2_line_stab": so2_s5,
        "so5_5plus11_o2_reflections": o2_r5,
        "so5_5plus11_harmonics_2468": h5,
        "so5_5plus11_min_abs_cos_minus_1_5": float(min_acc5),
        "so5_7plus8_so2_line_stab": so2_s15,
        "so5_7plus8_o2_reflections": o2_r15,
        "so5_7plus8_harmonics_2_to_12": h15,
        "so5_7plus8_min_abs_cos_minus_1_5": float(min_acc15),
        "so5_bz_window": so5_window,
        "n6_D3_check": {"so2_in_O2modZ2": so2_s6, "ref_in_O2modZ2": o2_r6},
        "n7_asym_witness": {
            "c": "3/10 + 2i/5",
            "thetas_rad": [float(t) for t in ts7_mp],
            "abs_M2_80dps": float(M2_7),
            "abs_M4_80dps": float(M4_7),
            "so2_stab_in_O2modZ2": so2_s7,
            "o2_ref_in_O2modZ2": o2_r7,
            "min_rot_gap_rad": float(min(rot_gaps7)),
            "min_ref_gap_rad": float(min(ref_gaps7)),
            "jmom_sv": jmom7_sv,
        },
        "full_jacobian_moduli_checks": full_jac_checks,
    }


# ---------------------------------------------------------------------------
# 5. Independent C++17 Verifier Compile + Run + Cross-Check
# ---------------------------------------------------------------------------
def run_cpp_verifier(cert_res: dict) -> dict:
    src = ROOT / "pg2q_gy_verify.cpp"
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "pg2q_gy_verify"
        subprocess.run(["g++", "-O2", "-std=c++17", str(src), "-o", str(exe)], check=True)
        proc = subprocess.run([str(exe)], check=True, capture_output=True, text=True)
    lines = proc.stdout.strip().splitlines()
    assert lines[-1] == "CPP17_ALL_PASS", f"C++17 verifier failed: {lines[-5:]}"
    # Cross-check C++17 PG2_320 and SO_321 against 80-dps mpmath
    cpp_pg320 = {}
    cpp_so321 = {}
    cpp_stab = {}
    for ln in lines:
        if ln.startswith("PG2_320 "):
            kv = dict(tok.split("=") for tok in ln.split()[1:])
            cpp_pg320[int(kv["q"])] = float(kv["ag"])
        elif ln.startswith("SO_321 "):
            kv = dict(tok.split("=") for tok in ln.split()[1:])
            cpp_so321[(int(kv["N"]), int(kv["n"]))] = float(kv["a321"])
        elif ln.startswith("PG22_STAB "):
            kv = dict(tok.split("=") for tok in ln.split()[1:])
            cpp_stab = {k: (int(v) if k != "min_piv" else float(v)) for k, v in kv.items()}
    max_pg_diff = 0.0
    for row in cert_res["pg2_320"]:
        diff = abs(cpp_pg320[row["q"]] - row["ag_320"])
        max_pg_diff = max(max_pg_diff, diff)
        assert diff < 1e-12, f"C++ vs mpmath PG2_320 mismatch q={row['q']}: {diff}"
    max_so_diff = 0.0
    for row in cert_res["so_321"]:
        diff = abs(cpp_so321[(row["N"], row["n"])] - row["alpha_321"])
        max_so_diff = max(max_so_diff, diff)
        assert diff < 1e-12, f"C++ vs mpmath SO_321 mismatch {row['label']}: {diff}"
    assert cpp_stab["rank"] == 97 and cpp_stab["nullity"] == 1
    return {
        "status": "PASS",
        "pg22_stab_householder": cpp_stab,
        "max_abs_diff_pg2_320_ag": max_pg_diff,
        "max_abs_diff_so_321_a": max_so_diff,
        "lines_count": len(lines),
    }


def verify_manifest() -> dict:
    mpath = ROOT / "manifest.json"
    if not mpath.exists():
        return {"present": False, "checked": 0}
    manifest = json.loads(mpath.read_text())
    checked = 0
    for rel, expected in manifest["files"].items():
        fp = ROOT / rel
        assert fp.exists(), f"Missing manifest file: {rel}"
        actual = sha256_file(fp)
        assert actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}"
        checked += 1
    return {"present": True, "checked": checked}


def run_tamper_suite() -> dict:
    results = []
    # 1-11: internal mathematical mutation tests
    math_mutations = [
        ("t1_ratio", lambda: run_sympy_checks("t1_ratio")),
        ("t1_b1g", lambda: run_sympy_checks("t1_b1g")),
        ("t3_threshold", lambda: run_sympy_checks("t3_threshold")),
        ("t2_lwx_ls", lambda: run_sympy_checks("t2_lwx_ls")),
        ("t2_ri_swap_seq", lambda: run_sympy_checks("t2_ri_swap_seq")),
        ("t2_pgj_ls", lambda: run_sympy_checks("t2_pgj_ls")),
        ("t2_tvz_qcd", lambda: run_sympy_checks("t2_tvz_qcd")),
        ("t2_sm_top", lambda: run_sympy_checks("t2_sm_top")),
        ("t4_joff_sign", lambda: run_sympy_checks("t4_joff_sign")),
        ("t4_m4_sign", lambda: run_sympy_checks("t4_m4_sign")),
        ("t4_m4_factor_N", lambda: run_sympy_checks("t4_m4_factor_N")),
        ("t4_jac_leg_omitted", lambda: run_so_audits("t4_jac_leg_omitted")),
        ("t4_jac_s2_sign", lambda: run_so_audits("t4_jac_s2_sign")),
        ("pg2_quartic_RI_split", lambda: run_sympy_checks("pg2_quartic_RI_split")),
        ("pg2_incidence", lambda: check_pg2_axioms_and_matrix("pg2_incidence")),
        ("pg2_y2_wrong", lambda: check_pg2_axioms_and_matrix("pg2_y2_wrong")),
        ("pg2_stab_null", lambda: check_pg2_axioms_and_matrix("pg2_stab_null")),
        ("su3_h2t", lambda: check_pg2_axioms_and_matrix("su3_h2t")),
        ("krawczyk_fail", lambda: run_certified_fixed_points("krawczyk_fail")),
        ("so13_stab_order", lambda: run_so_audits("so13_stab_order")),
        ("so5_stab", lambda: run_so_audits("so5_stab")),
        ("n7_asym_stab", lambda: run_so_audits("n7_asym_stab")),
    ]
    for name, fn in math_mutations:
        caught = False
        try:
            fn()
        except AssertionError:
            caught = True
        assert caught, f"Tamper test NOT caught: {name}"
        results.append({"name": name, "caught": True})

    # python3 -O and PYTHONOPTIMIZE=1 refusal
    p_opt = subprocess.run([sys.executable, "-O", "-B", str(ROOT / "verify.py")], capture_output=True, text=True)
    assert p_opt.returncode != 0 and "refuses" in (p_opt.stdout + p_opt.stderr)
    results.append({"name": "python3_O_refused", "caught": True})
    env_opt = dict(os.environ); env_opt["PYTHONOPTIMIZE"] = "1"
    p_opt2 = subprocess.run([sys.executable, "-B", str(ROOT / "verify.py")], capture_output=True, text=True, env=env_opt)
    assert p_opt2.returncode != 0 and "refuses" in (p_opt2.stdout + p_opt2.stderr)
    results.append({"name": "pythonoptimize_1_refused", "caught": True})

    # 18-22: manifest & artifact SHA-256 tamper tests (in temp copy)
    if (ROOT / "manifest.json").exists():
        manifest = json.loads((ROOT / "manifest.json").read_text())
        for target_rel in ("proof.md", "summary.json", "pg2q_gy_verify.cpp", "data/results.json", "trace/events.jsonl"):
            if target_rel not in manifest["files"]:
                continue
            with tempfile.TemporaryDirectory() as td:
                tp = Path(td)
                for rel in manifest["files"]:
                    dst = tp / rel
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    dst.write_bytes((ROOT / rel).read_bytes())
                (tp / target_rel).write_bytes((tp / target_rel).read_bytes() + b"\n")
                caught = False
                try:
                    actual = sha256_file(tp / target_rel)
                    assert actual == manifest["files"][target_rel]
                except AssertionError:
                    caught = True
                assert caught, f"Manifest tamper NOT caught: {target_rel}"
                results.append({"name": f"manifest_tamper_{target_rel.replace('/', '_')}", "caught": True})

    return {"passed": len(results), "total": len(results), "cases": results}


def write_outputs(results: dict, summary: dict) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    (DATA_DIR / "results.json").write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")
    (ROOT / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    lines = [
        "PC-1972 VERIFICATION OUTPUT (deterministic; no timestamps)",
        f"SYMPY_CHECKS=PASS y1sq_over_y2sq={results['sympy']['y1sq_over_y2sq']} rho_crit={results['sympy']['rho_crit']} lwx_ls_diff={results['sympy']['lwx_ls_2loop_yukawa_diff']} pgj_ls_diff={results['sympy']['pgj_ls_3loop_gauge_diff']} tvz_qcd_diff={results['sympy']['pgj_tvz_qcd_b2_diff']} sm_top={results['sympy']['sm_2loop_top_g3sq_yt2']},{results['sympy']['sm_2loop_top_g3_4']}",
        f"PG2_MATRIX=PASS pg22_beta_y1_res={results['pg2_matrix']['pg22_beta_y1_max_res']:.3e} stab_rank={results['pg2_matrix']['pg22_stab_rank']}/{results['pg2_matrix']['pg22_stab_matrix_shape'][1]} nullity={results['pg2_matrix']['pg22_stab_nullity']} dim_stab_GF={results['pg2_matrix']['pg22_stab_dim_G_F_stab']} 2loop_err={results['pg2_matrix']['pg22_2loop_pure_yukawa_max_err']:.3e} su3_h2t_err={results['pg2_matrix']['su3_h2t_err']:.3e}",
        f"PG2_210_COUNT={len(results['fixed_points']['pg2_210'])} q11_Nc_alpha={next(r['Nc_alpha_star'] for r in results['fixed_points']['pg2_210'] if r['q']==11):.10f} q121_Nc_alpha={next(r['Nc_alpha_star'] for r in results['fixed_points']['pg2_210'] if r['q']==121):.10e}",
    ]
    for r in results["fixed_points"]["pg2_320"]:
        lines.append(
            f"PG2_320 q={r['q']} Nc={r['Nc']} ag_210={r['ag_210']:.10f} ag_320={r['ag_320']:.10f} a1={r['a1_320']:.10f} a2={r['a2_320']:.10f} res={r['residual_80dps']:.2e} krawczyk={int(r['krawczyk']['certified'])}"
        )
    for r in results["fixed_points"]["pg2_321_hybrid"]:
        lines.append(
            f"PG2_321_HYBRID q={r['q']} Nc={r['Nc']} ag={r['ag']:.10f} a1={r['a1']:.10f} a2={r['a2']:.10f} ah_proxy={r['ah_LS_proxy']:.10f} res={r['residual_80dps']:.2e} krawczyk={int(r['krawczyk']['certified'])}"
        )
    for r in results["fixed_points"]["so_321"]:
        lines.append(
            f"SO_321 {r['label']} a211={r['alpha_211']:.10e} a321={r['alpha_321']:.10e} shift_pct={r['shift_pct']:+.6f} res={r['residual_80dps']:.2e} krawczyk={int(r['krawczyk']['certified'])}"
        )
    sa = results["so_audits"]
    lines.append(
        f"SO13_AUDIT stab_rank={sa['so13_total_stab_rank']} order_U60={sa['so13_stab_order_U60xSO2_mod_Z2']} order_SU60={sa['so13_stab_order_SU60xSO2_mod_Z2']} diag_moduli={sa['so13_diag_moduli_dim']} offdiag={sa['so13_offdiag_counts']['neg']}/{sa['so13_offdiag_counts']['zero']}/{sa['so13_offdiag_counts']['pos']} t_pos={sa['so13_quartic_t_pos']:.10f}"
    )
    lines.append(
        f"SO5_5PLUS11 so2_stab={sa['so5_5plus11_so2_line_stab']} o2_ref={sa['so5_5plus11_o2_reflections']} min_acc={sa['so5_5plus11_min_abs_cos_minus_1_5']:.6f} b0=1/3"
    )
    lines.append(
        f"SO5_7PLUS8 so2_stab={sa['so5_7plus8_so2_line_stab']} o2_ref={sa['so5_7plus8_o2_reflections']} min_acc={sa['so5_7plus8_min_abs_cos_minus_1_5']:.6f} b0=1"
    )
    nw = sa["n7_asym_witness"]
    lines.append(
        f"N7_ASYM_O2MODZ2 so2_stab={nw['so2_stab_in_O2modZ2']} o2_ref={nw['o2_ref_in_O2modZ2']} abs_M2={nw['abs_M2_80dps']:.2e} abs_M4={nw['abs_M4_80dps']:.2e} min_rot={nw['min_rot_gap_rad']:.4f} min_ref={nw['min_ref_gap_rad']:.4f} jmom_min_sv={nw['jmom_sv'][-1]:.4f}"
    )
    fj = sa["full_jacobian_moduli_checks"]
    lines.append(
        f"FULL_JAC_321 so13_rk={fj['SO13_n60_321']['rank']}/{fj['SO13_n60_321']['dim']}(mod={fj['SO13_n60_321']['moduli_dim']}) so5_16_rk={fj['SO5_n16_321']['rank']}/{fj['SO5_n16_321']['dim']}(mod={fj['SO5_n16_321']['moduli_dim']}) so5_15_rk={fj['SO5_n15_321']['rank']}/{fj['SO5_n15_321']['dim']}(mod={fj['SO5_n15_321']['moduli_dim']}) max_fd_err={max(fj[k]['max_fd_err'] for k in ('SO13_n60_321','SO5_n16_321','SO5_n15_321')):.2e}"
    )
    q19_ri = next(r["ri_splitting_exponent_ln_mu"] for r in results["fixed_points"]["pg2_320"] if r["q"] == 19)
    lines.append(
        f"PG22_REV2 flag_only_err={results['pg2_matrix']['pg22_pgj_flag_only_err']:.2e} lamR_split={results['pg2_matrix']['pg22_quartic_lambda_R_split_val']:.6f} box_3P1f={results['pg2_matrix']['pg22_box_3P1f_RRR_vs_III'][0]:.4f}/{results['pg2_matrix']['pg22_box_3P1f_RRR_vs_III'][1]:.4f} q19_ri_exp={q19_ri:.10f}"
    )
    lines.append(
        f"CPP17_CROSSCHECK={results['cpp17']['status']} max_diff_pg2_320={results['cpp17']['max_abs_diff_pg2_320_ag']:.3e} max_diff_so_321={results['cpp17']['max_abs_diff_so_321_a']:.3e} pg22_stab_qr_rank={results['cpp17']['pg22_stab_householder']['rank']}"
    )
    if summary["manifest"]["present"]:
        lines.append(f"MANIFEST_SHA256=PASS checked={summary['manifest']['checked']}")
    if summary["tamper_suite"] is not None:
        lines.append(f"TAMPER_SUITE={summary['tamper_suite']['passed']}/{summary['tamper_suite']['total']}")
    lines.append("ALL_CHECKS_PASSED")
    (ROOT / "check_output.txt").write_text("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tamper-suite", action="store_true")
    parser.add_argument("--write", action="store_true", help="Write data/results.json, summary.json, check_output.txt")
    args = parser.parse_args()

    sym = run_sympy_checks()
    pg2 = check_pg2_axioms_and_matrix()
    fps = run_certified_fixed_points()
    soa = run_so_audits()
    cpp = run_cpp_verifier(fps)
    man = verify_manifest()
    tamper = run_tamper_suite() if args.tamper_suite else None

    results = {
        "sympy": sym,
        "pg2_matrix": pg2,
        "fixed_points": fps,
        "so_audits": soa,
        "cpp17": cpp,
    }
    summary = {
        "problem": "PC-1972",
        "claim": "partial result",
        "sympy_diff_zero": (
            sym["lwx_ls_2loop_yukawa_diff"] == "0"
            and sym["pgj_ls_3loop_gauge_diff"] == "0"
            and sym["pgj_tvz_qcd_b2_diff"] == "0"
        ),
        "pg2_210_count": len(fps["pg2_210"]),
        "pg2_320_certified_count": sum(1 for r in fps["pg2_320"] if r["krawczyk"]["certified"]),
        "pg2_321_hybrid_certified_count": sum(1 for r in fps["pg2_321_hybrid"] if r["krawczyk"]["certified"]),
        "so_321_certified_count": sum(1 for r in fps["so_321"] if r["krawczyk"]["certified"]),
        "cpp17_status": cpp["status"],
        "manifest": man,
        "tamper_suite": ({"passed": tamper["passed"], "total": tamper["total"]} if tamper else None),
    }
    if args.write:
        write_outputs(results, summary)
    else:
        # Print check_output lines directly to stdout for byte-identical double-run comparison
        lines = [
            "PC-1972 VERIFICATION OUTPUT (deterministic; no timestamps)",
            f"SYMPY_CHECKS=PASS y1sq_over_y2sq={sym['y1sq_over_y2sq']} rho_crit={sym['rho_crit']} lwx_ls_diff={sym['lwx_ls_2loop_yukawa_diff']} pgj_ls_diff={sym['pgj_ls_3loop_gauge_diff']} tvz_qcd_diff={sym['pgj_tvz_qcd_b2_diff']} sm_top={sym['sm_2loop_top_g3sq_yt2']},{sym['sm_2loop_top_g3_4']}",
            f"PG2_MATRIX=PASS pg22_beta_y1_res={pg2['pg22_beta_y1_max_res']:.3e} stab_rank={pg2['pg22_stab_rank']}/{pg2['pg22_stab_matrix_shape'][1]} nullity={pg2['pg22_stab_nullity']} dim_stab_GF={pg2['pg22_stab_dim_G_F_stab']} 2loop_err={pg2['pg22_2loop_pure_yukawa_max_err']:.3e} su3_h2t_err={pg2['su3_h2t_err']:.3e}",
            f"PG2_210_COUNT={len(fps['pg2_210'])} q11_Nc_alpha={next(r['Nc_alpha_star'] for r in fps['pg2_210'] if r['q']==11):.10f} q121_Nc_alpha={next(r['Nc_alpha_star'] for r in fps['pg2_210'] if r['q']==121):.10e}",
        ]
        for r in fps["pg2_320"]:
            lines.append(
                f"PG2_320 q={r['q']} Nc={r['Nc']} ag_210={r['ag_210']:.10f} ag_320={r['ag_320']:.10f} a1={r['a1_320']:.10f} a2={r['a2_320']:.10f} res={r['residual_80dps']:.2e} krawczyk={int(r['krawczyk']['certified'])}"
            )
        for r in fps["pg2_321_hybrid"]:
            lines.append(
                f"PG2_321_HYBRID q={r['q']} Nc={r['Nc']} ag={r['ag']:.10f} a1={r['a1']:.10f} a2={r['a2']:.10f} ah_proxy={r['ah_LS_proxy']:.10f} res={r['residual_80dps']:.2e} krawczyk={int(r['krawczyk']['certified'])}"
            )
        for r in fps["so_321"]:
            lines.append(
                f"SO_321 {r['label']} a211={r['alpha_211']:.10e} a321={r['alpha_321']:.10e} shift_pct={r['shift_pct']:+.6f} res={r['residual_80dps']:.2e} krawczyk={int(r['krawczyk']['certified'])}"
            )
        lines.append(
            f"SO13_AUDIT stab_rank={soa['so13_total_stab_rank']} order_U60={soa['so13_stab_order_U60xSO2_mod_Z2']} order_SU60={soa['so13_stab_order_SU60xSO2_mod_Z2']} diag_moduli={soa['so13_diag_moduli_dim']} offdiag={soa['so13_offdiag_counts']['neg']}/{soa['so13_offdiag_counts']['zero']}/{soa['so13_offdiag_counts']['pos']} t_pos={soa['so13_quartic_t_pos']:.10f}"
        )
        lines.append(
            f"SO5_5PLUS11 so2_stab={soa['so5_5plus11_so2_line_stab']} o2_ref={soa['so5_5plus11_o2_reflections']} min_acc={soa['so5_5plus11_min_abs_cos_minus_1_5']:.6f} b0=1/3"
        )
        lines.append(
            f"SO5_7PLUS8 so2_stab={soa['so5_7plus8_so2_line_stab']} o2_ref={soa['so5_7plus8_o2_reflections']} min_acc={soa['so5_7plus8_min_abs_cos_minus_1_5']:.6f} b0=1"
        )
        nw = soa["n7_asym_witness"]
        lines.append(
            f"N7_ASYM_O2MODZ2 so2_stab={nw['so2_stab_in_O2modZ2']} o2_ref={nw['o2_ref_in_O2modZ2']} abs_M2={nw['abs_M2_80dps']:.2e} abs_M4={nw['abs_M4_80dps']:.2e} min_rot={nw['min_rot_gap_rad']:.4f} min_ref={nw['min_ref_gap_rad']:.4f} jmom_min_sv={nw['jmom_sv'][-1]:.4f}"
        )
        fj = soa["full_jacobian_moduli_checks"]
        lines.append(
            f"FULL_JAC_321 so13_rk={fj['SO13_n60_321']['rank']}/{fj['SO13_n60_321']['dim']}(mod={fj['SO13_n60_321']['moduli_dim']}) so5_16_rk={fj['SO5_n16_321']['rank']}/{fj['SO5_n16_321']['dim']}(mod={fj['SO5_n16_321']['moduli_dim']}) so5_15_rk={fj['SO5_n15_321']['rank']}/{fj['SO5_n15_321']['dim']}(mod={fj['SO5_n15_321']['moduli_dim']}) max_fd_err={max(fj[k]['max_fd_err'] for k in ('SO13_n60_321','SO5_n16_321','SO5_n15_321')):.2e}"
        )
        q19_ri = next(r["ri_splitting_exponent_ln_mu"] for r in fps["pg2_320"] if r["q"] == 19)
        lines.append(
            f"PG22_REV2 flag_only_err={pg2['pg22_pgj_flag_only_err']:.2e} lamR_split={pg2['pg22_quartic_lambda_R_split_val']:.6f} box_3P1f={pg2['pg22_box_3P1f_RRR_vs_III'][0]:.4f}/{pg2['pg22_box_3P1f_RRR_vs_III'][1]:.4f} q19_ri_exp={q19_ri:.10f}"
        )
        lines.append(
            f"CPP17_CROSSCHECK={cpp['status']} max_diff_pg2_320={cpp['max_abs_diff_pg2_320_ag']:.3e} max_diff_so_321={cpp['max_abs_diff_so_321_a']:.3e} pg22_stab_qr_rank={cpp['pg22_stab_householder']['rank']}"
        )
        if man["present"]:
            lines.append(f"MANIFEST_SHA256=PASS checked={man['checked']}")
        if tamper is not None:
            lines.append(f"TAMPER_SUITE={tamper['passed']}/{tamper['total']}")
        lines.append("ALL_CHECKS_PASSED")
        print("\n".join(lines))


if __name__ == "__main__":
    main()
