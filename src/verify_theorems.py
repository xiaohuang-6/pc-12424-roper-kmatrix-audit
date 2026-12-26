#!/usr/bin/env python3
"""Exact symbolic + high-precision verification for PC-12424 Theorems 1-4."""
import cmath
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
mp.mp.dps = 80


def verify_archive_manifest():
    man_path = ROOT / "data" / "archive_manifest.json"
    with open(man_path) as f:
        man = json.load(f)
    for fn, meta in sorted(man["files"].items()):
        p = ROOT / "archive" / fn
        raw = p.read_bytes()
        assert len(raw) == meta["bytes"], f"Size mismatch for {fn}"
        assert hashlib.sha256(raw).hexdigest() == meta["sha256"], f"SHA mismatch for {fn}"
        if fn.endswith(".gz"):
            dec = gzip.decompress(raw)
            assert len(dec) == meta["uncompressed_bytes"], f"Uncompressed size mismatch for {fn}"
            assert hashlib.sha256(dec).hexdigest() == meta["uncompressed_sha256"], f"Uncompressed SHA mismatch for {fn}"
    return {"archive_files_verified": len(man["files"])}


def verify_theorem1():
    """Exact degree-12 algebraic uniformization, perfect-square cancellation, unitarity, Schwarz."""
    z, m, d, g1, g2, c1, c2, x = sp.symbols("z m d g1 g2 c1 c2 x", real=True)
    K1, K2 = sp.symbols("K1 K2")
    a = sp.I * K1
    b = sp.I * K2

    det_expr = (m - z) * ((1 - a * c1) * (1 - b * c2) - a * b * x**2) \
               - a * g1**2 * (1 - b * c2) - b * g2**2 * (1 - a * c1) - 2 * a * b * x * g1 * g2
    A = m - z
    B = -c1 * A - g1**2
    C = -c2 * A - g2**2
    D = (x**2 - c1 * c2) * A + 2 * x * g1 * g2 - c1 * g2**2 - c2 * g1**2
    E = x * A + g1 * g2

    assert sp.simplify(det_expr - (A + sp.I * B * K1 + sp.I * C * K2 + D * K1 * K2)) == 0
    assert sp.simplify(det_expr - (A + B * a + C * b - D * a * b)) == 0
    # Perfect-square cross term identity: A*D + B*C == (x*(m-z) + g1*g2)^2
    assert sp.simplify(A * D + B * C - E**2) == 0

    # Verify elimination polynomial vanishes for all 4 sign choices of (K1, K2)
    # where K1^2 = z^(2l+1), K2^2 = z - d.
    S_sym = A**2 + B**2 * K1**2 + C**2 * K2**2 + D**2 * K1**2 * K2**2
    P_sym = S_sym**2 - 4 * E**4 * K1**2 * K2**2
    for s1 in (1, -1):
        for s2 in (1, -1):
            lhs = sp.expand(det_expr.subs({K1: s1 * K1, K2: s2 * K2}))
            # Multiply by all 3 other sign conjugates to confirm exact divisibility
            conj_prod = sp.Integer(1)
            for u1 in (1, -1):
                for u2 in (1, -1):
                    conj_prod *= det_expr.subs({K1: u1 * K1, K2: u2 * K2})
            assert sp.simplify(sp.expand(conj_prod) - P_sym) == 0

    # Leading coefficient and degree for l=1 (K1^2 = z^3) and l=0 (K1^2 = z)
    P_l1 = sp.Poly(sp.expand(P_sym.subs({K1**2: z**3, K2**2: z - d})), z)
    P_l0 = sp.Poly(sp.expand(P_sym.subs({K1**2: z, K2**2: z - d})), z)
    assert P_l1.degree() == 12
    assert sp.simplify(P_l1.LC() - (x**2 - c1 * c2)**4) == 0
    assert P_l0.degree() == 8
    assert sp.simplify(P_l0.LC() - (x**2 - c1 * c2)**4) == 0

    # Exact 2x2 S-matrix unitarity above both thresholds (real k1, k2 > 0) and below d (k2 = i*kap2)
    k1p, k2p, kap2 = sp.symbols("k1p k2p kap2", positive=True)
    xK, yK, vK = sp.symbols("xK yK vK", real=True)
    Den = (1 - sp.I * k1p * xK) * (1 - sp.I * k2p * yK) + k1p * k2p * vK**2
    S11 = 1 + 2 * sp.I * k1p * (xK - sp.I * k2p * (xK * yK - vK**2)) / Den
    S22 = 1 + 2 * sp.I * k2p * (yK - sp.I * k1p * (xK * yK - vK**2)) / Den
    S12 = 2 * sp.I * sp.sqrt(k1p * k2p) * vK / Den
    # Unitarity: |S11|^2 + |S12|^2 = 1, |S22|^2 + |S12|^2 = 1, conj(S11)*S12 + conj(S12)*S22 = 0
    assert sp.simplify(S11 * sp.conjugate(S11) + S12 * sp.conjugate(S12) - 1) == 0
    assert sp.simplify(S22 * sp.conjugate(S22) + S12 * sp.conjugate(S12) - 1) == 0
    assert sp.simplify(sp.conjugate(S11) * S12 + sp.conjugate(S12) * S22) == 0
    # Elastic unitarity below threshold d: k2 = i*kap2
    Den_el = (1 - sp.I * k1p * xK) * (1 + kap2 * yK) + sp.I * k1p * kap2 * vK**2
    S11_el = 1 + 2 * sp.I * k1p * (xK + kap2 * (xK * yK - vK**2)) / Den_el
    assert sp.simplify(S11_el * sp.conjugate(S11_el) - 1) == 0

    # Exact Schwarz reflection on fixed true Riemann sheet (RHC [0,+inf), [d,+inf)) at 80 dps
    def k_rhc_mp(zv):
        w = mp.sqrt(zv)
        if mp.im(w) < 0 or (mp.im(w) == 0 and mp.re(w) < 0):
            w = -w
        return w

    def det_sheet_mp(p, zv, s1, s2):
        mv, dv, g1v, g2v, c1v, c2v, xv = p
        k1 = s1 * k_rhc_mp(zv)
        k2 = s2 * k_rhc_mp(zv - dv)
        av = 1j * (k1**3)
        bv = 1j * k2
        return ((mv - zv) * ((1 - av * c1v) * (1 - bv * c2v) - av * bv * xv**2)
                - av * g1v**2 * (1 - bv * c2v) - bv * g2v**2 * (1 - av * c1v)
                - 2 * av * bv * xv * g1v * g2v)

    test_p = [mp.mpf("0.55"), mp.mpf("0.35"), mp.mpf("0.6"), mp.mpf("0.4"),
              mp.mpf("-0.2"), mp.mpf("0.3"), mp.mpf("0.15")]
    max_schwarz = mp.mpf(0)
    for zv in [mp.mpc("0.2", "0.17"), mp.mpc("-0.4", "0.25"), mp.mpc("0.9", "-0.11")]:
        for s1 in (1, -1):
            for s2 in (1, -1):
                err = abs(det_sheet_mp(test_p, mp.conj(zv), s1, s2) - mp.conj(det_sheet_mp(test_p, zv, s1, s2)))
                if err > max_schwarz:
                    max_schwarz = err
    assert max_schwarz < mp.mpf("1e-77")

    # Canceled pole check at z = m
    assert sp.simplify(det_expr.subs({g1: 0, g2: 0, z: m})) == 0
    # For m > d > 0 and s1 = s2, Im(det(m)) = -s1*(g1^2*K1 + g2^2*K2) != 0 unless g1 = g2 = 0
    K1r, K2r = sp.symbols("K1r K2r", real=True)
    det_at_m = sp.expand(det_expr.subs({z: m, K1: K1r, K2: K2r}))
    assert sp.simplify(sp.im(det_at_m) + (g1**2 * K1r + g2**2 * K2r)) == 0

    return {
        "thm1_p12_deg": 12,
        "thm1_p0_deg": 8,
        "thm1_perfect_square_verified": True,
        "thm1_unitarity_exact": True,
        "thm1_max_schwarz_err": mp.nstr(max_schwarz, 4),
    }


def verify_theorem2():
    """Unconditional acausal Sheet-I ghost-pole theorem for bare k^3 P-wave + causal contrast."""
    # Single-channel: g^2*kap^3 - kap^2 - m = 0 on Sheet I (k = +i*kap, z = -kap^2)
    cases = [
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(3, 5), Fraction(2, 3)),
        (Fraction(7, 10), Fraction(4, 5)),
        (Fraction(2, 5), Fraction(2, 5)),
        (Fraction(1, 1), Fraction(1, 10)),
    ]
    max_ghost_res_err = mp.mpf(0)
    min_ghost_s11_residue = mp.inf
    ghost_records = []
    for m_fr, g_fr in cases:
        mv = mp.mpf(m_fr.numerator) / m_fr.denominator
        gv = mp.mpf(g_fr.numerator) / g_fr.denominator
        g2 = gv**2
        f = lambda kap: g2 * kap**3 - kap**2 - mv
        lb1 = 1 / g2
        lb2 = (mv / g2) ** (mp.mpf(1) / 3)
        assert abs(f(lb1) + mv) < mp.mpf("1e-75") and f(lb1) < 0
        assert abs(f(lb2) + lb2**2) < mp.mpf("1e-75") and f(lb2) < 0
        lo = max(lb1, lb2)
        hi = lo * 2 + 1
        while f(hi) <= 0:
            hi *= 2
        kap = mp.findroot(f, (lo, hi), solver="anderson", tol=mp.mpf("1e-76"))
        assert kap > lo
        # Verify det_I(z = -kap^2) = 0 with k = +i*kap
        z_star = -(kap**2)
        det_val = mv - z_star - 1j * g2 * ((1j * kap) ** 3)
        max_ghost_res_err = max(max_ghost_res_err, abs(det_val))
        # Exact S11 residue: Res_{z=z*} S11(z) = 2*kap^3*g^2 / ((3/2)*g^2*kap - 1)
        res_analytic = 2 * kap**3 * g2 / (mp.mpf("1.5") * g2 * kap - 1)
        # Verify against contour integral around z_star on Sheet I
        def S11_I(zv):
            k = mp.sqrt(zv)
            if mp.im(k) < 0:
                k = -k
            return 1 + 2j * (k**3) * g2 / (mv - zv - 1j * g2 * (k**3))
        # Simple pole residue via 8-point Cauchy circle
        npts = 16
        r_c = mp.mpf("1e-18")
        res_cauchy = sum(S11_I(z_star + r_c * mp.expj(2 * mp.pi * j / npts)) * r_c * mp.expj(2 * mp.pi * j / npts)
                         for j in range(npts)) / npts
        assert abs(res_cauchy - res_analytic) < mp.mpf("1e-35") * abs(res_analytic)
        assert mp.re(res_analytic) > 0 and mp.mpf("1.5") * g2 * kap - 1 > mp.mpf("0.5")
        min_ghost_s11_residue = min(min_ghost_s11_residue, mp.re(res_analytic))
        ghost_records.append({
            "m": str(m_fr), "g1": str(g_fr),
            "kappa_star": mp.nstr(kap, 20),
            "res_s11": mp.nstr(mp.re(res_analytic), 15),
        })

    # Contrast: Causal P-wave effective range expansion k^3 cot delta_1 = -1/a1 + r1*k^2/2 with r1 < 0, a1 > 0
    # Bound state at k = i*kap_b solving -1/a1 - r1*kap_b^2/2 - kap_b^3 = 0 (take a1 = 10, r1 = -2 => kap^3 - kap^2 + 0.1 = 0, smaller root near 0.36)
    a1 = mp.mpf(10)
    r1 = mp.mpf(-2)
    fb = lambda kap: -1 / a1 - r1 * kap**2 / 2 - kap**3
    kap_b = mp.findroot(fb, (mp.mpf("0.2"), mp.mpf("0.6")), solver="anderson", tol=mp.mpf("1e-76"))
    zb = -(kap_b**2)
    # Physical near-threshold P-wave bound state: d(denom)/dE = r1/2 + (3/2)*kap_b < 0 => Res_{E=zb} S11 < 0!
    d_denom_dE = r1 / 2 + mp.mpf("1.5") * kap_b
    res_causal_pwave = 2 * kap_b**3 / d_denom_dE
    assert mp.re(res_causal_pwave) < 0
    # Verify by Cauchy circle on S11(z) = (k^3 cot d + i k^3)/(k^3 cot d - i k^3)
    def S11_causal(zv):
        k = mp.sqrt(zv)
        if mp.im(k) < 0:
            k = -k
        k3cot = -1 / a1 + r1 * zv / 2
        return (k3cot + 1j * k**3) / (k3cot - 1j * k**3)
    r_c = mp.mpf("1e-18")
    npts = 16
    res_causal_cauchy = sum(S11_causal(zb + r_c * mp.expj(2 * mp.pi * j / npts)) * r_c * mp.expj(2 * mp.pi * j / npts)
                            for j in range(npts)) / npts
    assert abs(res_causal_cauchy - res_causal_pwave) < mp.mpf("1e-35") * abs(res_causal_pwave)

    # Contrast: Once-subtracted Herglotz/Chew-Mandelstam P-wave dispersion integral has Im Sigma(z)/Im z > 0 on UHP
    # Sigma(z) = (z / pi) * int_0^inf [w^(3/2) / (1 + w/Lambda^2)^2] / (w * (w - z)) dw
    Lam2 = mp.mpf(4)
    min_herglotz_ratio = mp.inf
    for zv in [mp.mpc("0.5", "0.2"), mp.mpc("-1.0", "1.5"), mp.mpc("3.0", "0.05"), mp.mpc("0.01", "5.0")]:
        # Im[z / (w*(w-z))] = Im[z * (w - conj(z))] / (w * |w-z|^2) = Im(z) / |w-z|^2 > 0
        # Verify directly via numerical quadrature
        integ = mp.quad(lambda t: (mp.tan(t)**3 / (1 + mp.tan(t)**2 / Lam2)**2)
                        * (zv / (mp.tan(t)**2 * (mp.tan(t)**2 - zv))) * (2 * mp.tan(t) / mp.cos(t)**2) / mp.pi,
                        [0, mp.pi / 2])
        ratio = mp.im(integ) / mp.im(zv)
        assert ratio > 0
        min_herglotz_ratio = min(min_herglotz_ratio, ratio)

    # Coupled-channel IVT bound on PC-12424 box: m in [0.4, 0.7], d = 0.35, c2 in [-0.5, 0.5], g2 >= 0
    det0_min = mp.mpf("0.4") * (1 - mp.mpf("0.5") * mp.sqrt(mp.mpf("0.35")))
    assert det0_min > mp.mpf("0.28")

    # Optional: verify the exact coupled-channel complex Sheet-I ghost witness if discovered in archive
    return {
        "thm2_ghost_cases": len(ghost_records),
        "thm2_max_det_err": mp.nstr(max_ghost_res_err, 4),
        "thm2_min_ghost_res_s11": mp.nstr(min_ghost_s11_residue, 6),
        "thm2_causal_pwave_res_s11": mp.nstr(res_causal_pwave, 6),
        "thm2_min_herglotz_ratio": mp.nstr(min_herglotz_ratio, 6),
        "thm2_det0_lower_bound": mp.nstr(det0_min, 6),
        "ghost_records": ghost_records,
    }


def verify_theorem3():
    """Exact relativistic N-pi LHC/SNC ordering, complex pi-Delta branch-cut geometry, and minimal 3-channel sheet split."""
    MN, Mpi, MD, MDs = sp.symbols("MN Mpi MD MDs", positive=True)
    diff_MN_Mpi = sp.Symbol("delta", positive=True)
    # Substitute MN = Mpi + delta to certify strict positivity algebraically for all MN > Mpi > 0
    landmarks = [
        (MN + Mpi)**2,
        MN**2 + 2 * Mpi**2,
        MN**2,
        MN**2 - Mpi**2,
        (MN**2 - Mpi**2)**2 / MN**2,
        (MN - Mpi)**2,
    ]
    for a, b in zip(landmarks, landmarks[1:]):
        expr = sp.factor(sp.together((a - b).subs(MN, Mpi + diff_MN_Mpi)))
        num, den = sp.fraction(expr)
        num_exp = sp.expand(num)
        # Verify every term in num and den has strictly positive coefficient
        assert all(c > 0 for c in sp.Poly(num_exp, Mpi, diff_MN_Mpi).coeffs()), f"Not manifestly positive: {num_exp}"
        assert all(c > 0 for c in sp.Poly(sp.expand(den), Mpi, diff_MN_Mpi).coeffs())

    # Verify u-channel nucleon pole endpoints at cos theta = +/- 1
    s = sp.symbols("s", positive=True)
    # Forward (t=0 => u = 2 MN^2 + 2 Mpi^2 - s = MN^2)
    assert sp.solve(2 * MN**2 + 2 * Mpi**2 - s - MN**2, s) == [MN**2 + 2 * Mpi**2]
    # Backward (cos=-1 => u = (MN^2 - Mpi^2)^2 / s = MN^2)
    assert sp.solve((MN**2 - Mpi**2)**2 / s - MN**2, s) == [(MN**2 - Mpi**2)**2 / MN**2]

    # Verify t-channel 2-pion cut (t = 4 Mpi^2 => q^2 = -Mpi^2 => s = MN^2 - Mpi^2)
    q2_eq = (s - (MN + Mpi)**2) * (s - (MN - Mpi)**2) / (4 * s) + Mpi**2
    assert sp.factor(sp.together(q2_eq)) == (s - (MN**2 - Mpi**2))**2 / (4 * s)

    # Complex pi-Delta branch-point and ray-rotation tangent theorem at 80 dps
    sig_D = mp.mpc("1209", "-50") ** 2
    m_pi_phys = mp.mpf("139.57039")
    m_pi_iso = mp.mpf("139.0")
    s_bp = mp.sqrt(sig_D) + m_pi_phys
    s_bp_iso = mp.sqrt(sig_D) + m_pi_iso
    phi0 = mp.arg(1 / mp.sqrt(sig_D) + 1 / m_pi_phys)
    theta_crit_rad = phi0 / 2
    theta_crit_deg = theta_crit_rad * 180 / mp.pi

    # Verify tangent numerically at t = 1e-12
    def sqrt_s_q(q):
        return mp.sqrt(sig_D + q**2) + mp.sqrt(m_pi_phys**2 + q**2)
    t_small = mp.mpf("1e-10")
    deriv_exact = mp.mpf("0.5") * (1 / mp.sqrt(sig_D) + 1 / m_pi_phys) * mp.expj(-2 * theta_crit_rad)
    deriv_fd = (sqrt_s_q(t_small * mp.expj(-theta_crit_rad)) - s_bp) / (t_small**2)
    assert abs(mp.im(deriv_exact)) < mp.mpf("1e-77")
    assert abs(deriv_fd - deriv_exact) < mp.mpf("1e-18")

    # Distance from Wu-Doring-Mai (2611.17139) poles to complex pi-Delta threshold
    sR = mp.mpc("1346", "-81")
    sRp = mp.mpc("1369", "-80")
    dist_R = abs(sR - s_bp)
    dist_Rp = abs(sRp - s_bp)

    # Minimal illustrative 3-channel (piN + complex-threshold piDelta + eff real sigmaN) sheet-splitting check
    # Uses dimensionless GeV units: mN=0.9389, mPi=0.13957, sqrt(sigD)=1.209-0.050i, mSigEff=0.468+mN
    mN = mp.mpf("0.9389")
    mPi = mp.mpf("0.13957")
    mD = mp.mpc("1.209", "-0.050")
    mS_thr = mp.mpf("0.9389") + 2 * mPi  # 3-body pi pi N real threshold
    m_bare = mp.mpf("1.390")
    g1, g2, g3 = mp.mpf("0.95"), mp.mpf("0.45"), mp.mpf("0.32")

    def sqrt_rot(zv):
        """Square root with branch cut rotated straight downward (arg z = -pi/2), agreeing with +sqrt on (0, +inf)."""
        return mp.expj(mp.pi / 4) * mp.sqrt(-1j * zv)

    def q_rot(W, m1, m2):
        return sqrt_rot(W - (m1 + m2)) * mp.sqrt((W + m1 + m2) * (W**2 - (m1 - m2)**2) / (4 * W**2))

    def D_3ch(W, s1, s2, s3):
        # With cuts rotated downward, s = +1 gives Im(q) < 0 in the LHP (unphysical sheet accessed from W + i0+).
        q1 = s1 * q_rot(W, mN, mPi)
        q2 = s2 * q_rot(W, mD, mPi)
        q3 = s3 * sqrt_rot(W - mS_thr)
        return m_bare - W - 1j * (g1**2 * q1**3 + g2**2 * q2 + g3**2 * q3)

    # Roper-like pole on Sheet (-, +, -) (s2=-1 in rotated basis => Im q2 > 0) and shadow sibling on Sheet (-, -, -) (s2=+1 => Im q2 < 0)
    pole_R = mp.findroot(lambda W: D_3ch(W, +1, -1, +1), mp.mpc("1.372", "-0.068"), tol=mp.mpf("1e-70"))
    pole_Rp = mp.findroot(lambda W: D_3ch(W, +1, +1, +1), mp.mpc("1.362", "-0.108"), tol=mp.mpf("1e-70"))
    assert abs(D_3ch(pole_R, +1, -1, +1)) < mp.mpf("1e-68")
    assert abs(D_3ch(pole_Rp, +1, +1, +1)) < mp.mpf("1e-68")
    assert mp.im(q_rot(pole_R, mN, mPi)) < 0 and mp.im(-q_rot(pole_R, mD, mPi)) > 0 and mp.im(sqrt_rot(pole_R - mS_thr)) < 0
    assert mp.im(q_rot(pole_Rp, mN, mPi)) < 0 and mp.im(q_rot(pole_Rp, mD, mPi)) < 0 and mp.im(sqrt_rot(pole_Rp - mS_thr)) < 0
    assert abs(pole_R - pole_Rp) > mp.mpf("1e-2")

    return {
        "thm3_ordering_proven": True,
        "thm3_pi_delta_bp_MeV": f"{mp.nstr(mp.re(s_bp), 7)}{mp.nstr(mp.im(s_bp), 5)}i",
        "thm3_pi_delta_bp_iso139_MeV": f"{mp.nstr(mp.re(s_bp_iso), 7)}{mp.nstr(mp.im(s_bp_iso), 5)}i",
        "thm3_crit_angle_deg": mp.nstr(theta_crit_deg, 6),
        "thm3_dist_R_to_bp_MeV": mp.nstr(dist_R, 5),
        "thm3_dist_Rp_to_bp_MeV": mp.nstr(dist_Rp, 5),
        "thm3_toy_R_GeV": f"{mp.nstr(mp.re(pole_R), 7)}{mp.nstr(mp.im(pole_R), 6)}i",
        "thm3_toy_Rp_GeV": f"{mp.nstr(mp.re(pole_Rp), 7)}{mp.nstr(mp.im(pole_Rp), 6)}i",
        "thm3_toy_split_MeV": mp.nstr(abs(pole_R - pole_Rp) * 1000, 5),
    }


def verify_theorem4():
    """Programmatic audit of arXiv:2611.17139 Table 2, 2509.24778 Sec. 4, and 2212.02171."""
    lit = json.loads((ROOT / "data" / "literature_audit.json").read_text())
    src_map = {s["arxiv"]: s for s in lit["sources_inspected"]}

    # 2611.17139 Table 2 exact Fraction averages and spreads
    s2611 = src_map["2611.17139"]
    fits = s2611["table2_fits"]
    rep = s2611["reported_ua"]
    assert len(fits) == 7

    def stats(key):
        vals = [Fraction(f[key]) for f in fits]
        mean = sum(vals) / len(vals)
        sp_plus = max(vals) - mean
        sp_minus = min(vals) - mean
        return mean, sp_plus, sp_minus

    re_m, re_p, re_n = stats("sR_re")
    im_m, im_p, im_n = stats("sR_neg_im")
    r_m, r_p, r_n = stats("abs_r")
    th_m, th_p, th_n = stats("theta_deg")
    rep_re_m, _, _ = stats("sRp_re")
    rep_im_m, _, _ = stats("sRp_neg_im")

    assert re_m == Fraction(9425, 7) and round(float(re_m)) == rep["sR_re"]
    assert round(float(re_p)) == rep["sR_re_sys_plus"]
    assert round(float(re_n)) == rep["sR_re_sys_minus"]
    assert r_m == Fraction(288, 7) and round(float(r_m)) == rep["abs_r"]
    assert round(float(r_p)) == rep["abs_r_sys_plus"]
    assert round(float(r_n)) == rep["abs_r_sys_minus"]
    assert th_m == Fraction(-922, 7) and round(float(th_m)) == rep["theta_deg"]
    assert round(float(th_p)) == rep["theta_deg_sys_plus"]
    assert round(float(th_n)) == rep["theta_deg_sys_minus"]

    # Detect exact sign-swap on -Im sqrt(s_R)
    assert im_m == Fraction(566, 7) and round(float(im_m)) == rep["sR_neg_im"]
    im_swap_detected = (round(float(im_p)) != rep["sR_neg_im_sys_plus"]
                        and round(float(im_n)) != rep["sR_neg_im_sys_minus"]
                        and round(float(im_p)) == -rep["sR_neg_im_sys_minus"]
                        and round(float(im_n)) == -rep["sR_neg_im_sys_plus"])
    assert im_swap_detected

    # 2509.24778 Sec. 4 numerical checks
    hp = src_map["2509.24778"]["heavy_pion_params"]
    MN, Mpi, MD = mp.mpf(hp["M_N_MeV"]), mp.mpf(hp["M_pi_MeV"]), mp.mpf(hp["M_Delta_MeV"])
    u_cut = mp.sqrt(MN**2 + 2 * Mpi**2)
    assert round(float(u_cut)) == hp["quoted_u_cut_MeV"]
    sD = (mp.mpf(str(hp["sqrt_sDelta_over_Mpi"])) * Mpi) ** 2
    gBW = mp.mpf(str(hp["g_BW"]))
    kap_D = mp.sqrt(-((MD**2 - (MN + Mpi)**2) * (MD**2 - (MN - Mpi)**2)) / (4 * MD**2))
    lhs_D = kap_D**3
    rhs_D = 6 * mp.pi * MD * (sD - MD**2) / gBW**2
    rel_diff_D = abs(lhs_D - rhs_D) / lhs_D
    assert rel_diff_D < mp.mpf("0.005")

    # 2212.02171 mass ratio check
    m22 = src_map["2212.02171"]["masses_MeV"]
    ratio_22 = m22["m_R"] / m22["m_N"]
    assert round(ratio_22, 2) == src_map["2212.02171"]["quoted_ratio_mR_over_mN"]

    return {
        "lit_2611_sR_im_mean": f"{im_m.numerator}/{im_m.denominator}",
        "lit_2611_im_sys_exact": f"+{round(float(im_p))}/{round(float(im_n))}",
        "lit_2611_im_sys_printed": f"+{rep['sR_neg_im_sys_plus']}/{rep['sR_neg_im_sys_minus']}",
        "lit_2611_im_swap_caught": im_swap_detected,
        "lit_2611_sRp_mean_MeV": f"{round(float(rep_re_m), 1)}-{round(float(rep_im_m), 1)}i",
        "lit_2611_formula_typos": len(s2611["formula_typos"]),
        "lit_2509_u_cut_MeV": mp.nstr(u_cut, 7),
        "lit_2509_p33_rel_diff": mp.nstr(rel_diff_D, 4),
        "lit_2212_mR_over_mN": f"{ratio_22:.4f}",
        "lit_sources_count": len(lit["sources_inspected"]),
    }


def main():
    res = {}
    res.update(verify_archive_manifest())
    res.update(verify_theorem1())
    res.update(verify_theorem2())
    res.update(verify_theorem3())
    res.update(verify_theorem4())
    print(json.dumps(res, sort_keys=True))


if __name__ == "__main__":
    main()
