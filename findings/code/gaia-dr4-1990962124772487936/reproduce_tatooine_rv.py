#!/usr/bin/env python3
"""Standalone offline reproduction script for Gaia DR4 1990962124772487936:
Independent Keplerian RV fit to 33 raw Gaia DR4 RVS radial velocities + 125 G-band transits,
outer 1211-day RV mass upper limit (ruling out a stellar triple at >30 sigma),
astrometric mass, Holman & Wiegert (1999) dynamical stability, and 3D mutual inclination MC.
"""
import json
import os
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))


def solve_kepler(M, e):
    E = M.copy()
    for _ in range(15):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        dE = f / fp
        E -= dE
        if np.max(np.abs(dE)) < 1e-11:
            break
    return E


def rv_kepler(t, P, T0, e, omega_rad, K):
    M = 2.0 * np.pi * ((t - T0) / P)
    E = solve_kepler(M, e)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(E / 2.0), np.sqrt(1.0 - e) * np.cos(E / 2.0))
    return K * (np.cos(nu + omega_rad) + e * np.cos(omega_rad))


def solve_m2_dark(m1, fm):
    m2 = np.maximum(fm * 2.0, 0.5)
    for _ in range(30):
        f = (m2 ** 3) / ((m1 + m2) ** 2) - fm
        df = (3.0 * m2 ** 2 * (m1 + m2) - 2.0 * m2 ** 3) / ((m1 + m2) ** 3)
        m2 = np.maximum(1e-4, m2 - f / df)
    return m2


def main():
    with open(os.path.join(HERE, "rvs_epoch_1990962124772487936.json")) as f:
        rv_rows = json.load(f)
    valid_rv = [r for r in rv_rows if r.get("rv_validity_flag") and r.get("radial_velocity") is not None]
    t_rv = np.array([r["obs_time_rv"] for r in valid_rv], dtype=float)
    v_rv = np.array([r["radial_velocity"] for r in valid_rv], dtype=float)
    e_rv = np.array([r["radial_velocity_error"] for r in valid_rv], dtype=float)
    order = np.argsort(t_rv)
    t_rv, v_rv, e_rv = t_rv[order], v_rv[order], e_rv[order]

    def neg_ll(params):
        P, T0, sec, ses, K, gam = params
        e = sec ** 2 + ses ** 2
        if e >= 0.95 or P <= 1.0 or K <= 0:
            return 1e12
        w = np.arctan2(ses, sec)
        mod = gam + rv_kepler(t_rv, P, T0, e, w, K)
        return 0.5 * np.sum(((v_rv - mod) / e_rv) ** 2)

    best = None
    for T0_i in np.linspace(t_rv.min(), t_rv.min() + 14.376, 12):
        for w_i in np.linspace(-np.pi, np.pi, 8, endpoint=False):
            p0 = [14.376245, T0_i, np.sqrt(0.21) * np.cos(w_i), np.sqrt(0.21) * np.sin(w_i), 17.2, np.median(v_rv)]
            r = minimize(neg_ll, p0, method="Nelder-Mead", options={"maxiter": 5000})
            if best is None or r.fun < best.fun:
                best = r
    r = minimize(neg_ll, best.x, method="BFGS")
    P1, T01, sec1, ses1, K1, gam = r.x
    e1 = float(sec1 ** 2 + ses1 ** 2)
    w1 = float(np.arctan2(ses1, sec1))
    v_mod = gam + rv_kepler(t_rv, P1, T01, e1, w1, K1)
    resid = v_rv - v_mod
    chi2 = float(np.sum((resid / e_rv) ** 2))
    dof = int(len(t_rv) - 6)
    rms = float(np.sqrt(np.mean(resid ** 2)))

    # Outer P2 = 1211.0067 d residual test (from Gaia DR4 nss_multiple_orbits)
    P2, e2, w2 = 1211.0067, 0.5918, np.radians(104.187)
    T_ref = 2457936.875 - 2455197.5
    Tp2 = T_ref - 41.3731
    W = np.diag(1.0 / (e_rv ** 2))

    u2 = rv_kepler(t_rv, P2, Tp2, e2, w2, 1.0)
    Xf = np.column_stack([np.ones_like(t_rv), u2])
    cov_f = np.linalg.inv(Xf.T @ W @ Xf)
    beta_f = cov_f @ (Xf.T @ W @ resid)
    K2_fix, K2_fix_err = float(beta_f[1]), float(np.sqrt(cov_f[1, 1]))

    phi2 = 2.0 * np.pi * (t_rv - T_ref) / P2
    Xfr = np.column_stack([np.ones_like(t_rv), np.cos(phi2), np.sin(phi2)])
    cov_fr = np.linalg.inv(Xfr.T @ W @ Xfr)
    beta_fr = cov_fr @ (Xfr.T @ W @ resid)
    rng = np.random.default_rng(42)
    draws = rng.multivariate_normal(beta_fr[1:], cov_fr[1:, 1:], size=20000)
    K2_draws = np.hypot(draws[:, 0], draws[:, 1])
    K2_95, K2_997 = float(np.percentile(K2_draws, 95)), float(np.percentile(K2_draws, 99.7))

    Xlin = np.column_stack([np.ones_like(t_rv), (t_rv - np.mean(t_rv)) / 365.25])
    cov_l = np.linalg.inv(Xlin.T @ W @ Xlin)
    beta_l = cov_l @ (Xlin.T @ W @ resid)
    slope, slope_err = float(beta_l[1]), float(np.sqrt(cov_l[1, 1]))

    # Physical masses (M_A = 1.15 Msun from Gaia AP Teff=5944K, logg=4.30, [M/H]=+0.51, L=1.72 Lsun)
    fM_in = 1.03615e-7 * ((1.0 - e1 ** 2) ** 1.5) * (K1 ** 3) * P1
    M_A = 1.15
    M_B = float(solve_m2_dark(M_A, fM_in / (np.sin(np.radians(74.475)) ** 3)))
    M_AB = M_A + M_B

    sin_i2 = np.sin(np.radians(78.79))
    M_out_95 = float(solve_m2_dark(M_AB, (1.03615e-7 * (K2_95 ** 3) * P2) / (sin_i2 ** 3)))
    M_out_997 = float(solve_m2_dark(M_AB, (1.03615e-7 * (K2_997 ** 3) * P2) / (sin_i2 ** 3)))
    K2_fix_3s = abs(K2_fix) + 3.0 * K2_fix_err
    M_out_fix_3s = float(solve_m2_dark(M_AB, (1.03615e-7 * ((1.0 - e2 ** 2) ** 1.5) * (K2_fix_3s ** 3) * P2) / (sin_i2 ** 3)))

    # Astrometric mass (a2 = 0.12057 +/- 0.0340 mas, plx = 5.65925 mas)
    a2_au = 0.12057 / 5.65925
    a_tot_2 = (M_AB * ((P2 / 365.25) ** 2)) ** (1.0 / 3.0)
    M_p_mjup = float(M_AB * (a2_au / a_tot_2) * 1047.56)
    M_p_err_mjup = float(M_p_mjup * (0.0340 / 0.12057))

    # Holman & Wiegert (1999) stability & 3D mutual inclination MC
    a_bin = (M_AB * ((P1 / 365.25) ** 2)) ** (1.0 / 3.0)
    mu = M_B / M_AB
    a_crit = float(a_bin * (1.60 + 5.10 * e1 - 2.22 * e1**2 + 4.12 * mu - 4.27 * e1 * mu - 5.09 * mu**2 + 4.61 * e1**2 * mu**2))

    i1_mc = np.radians(rng.normal(65.88, 5.22, 50000))
    i2_mc = np.radians(rng.normal(78.79, 7.07, 50000))
    o1_mc = np.radians(rng.normal(40.81, 5.01, 50000))
    o2_mc = np.radians(rng.normal(48.30, 6.92, 50000))
    phi_mc = np.degrees(np.arccos(np.clip(np.cos(i1_mc)*np.cos(i2_mc) + np.sin(i1_mc)*np.sin(i2_mc)*np.cos(o1_mc-o2_mc), -1, 1)))

    # Photometry summary
    with open(os.path.join(HERE, "phot_epoch_1990962124772487936.json")) as f:
        prows = json.load(f)
    tg = np.array([x["g_obs_time"] for x in prows if x.get("g_mag") is not None and x.get("g_obs_time") is not None])
    gm = np.array([x["g_mag"] for x in prows if x.get("g_mag") is not None and x.get("g_obs_time") is not None])
    g_med = float(np.median(gm))
    g_mad = float(1.4826 * np.median(np.abs(gm - g_med)))

    out = {
        "source_id": 1990962124772487936,
        "n_rv": len(t_rv),
        "rv_baseline_days": round(float(np.ptp(t_rv)), 2),
        "P1_days": round(float(P1), 6),
        "T01_gaia_days": round(float(T01), 4),
        "e1": round(e1, 4),
        "omega1_deg": round(float(np.degrees(w1) % 360.0), 2),
        "K1_kms": round(float(K1), 3),
        "gamma_kms": round(float(gam), 3),
        "chi2_1k": round(chi2, 2),
        "dof_1k": dof,
        "chi2_red_1k": round(chi2 / dof, 3),
        "rms_resid_kms": round(rms, 3),
        "rv_slope_kms_yr": [round(slope, 3), round(slope_err, 3)],
        "K2_fixed_kms": [round(K2_fix, 3), round(K2_fix_err, 3)],
        "K2_free_95_997_kms": [round(K2_95, 3), round(K2_997, 3)],
        "M_B_Msun": round(M_B, 3),
        "M_out_95_mjup": round(M_out_95 * 1047.56, 1),
        "M_out_free_3sig_mjup": round(M_out_997 * 1047.56, 1),
        "M_out_fixed_3sig_mjup": round(M_out_fix_3s * 1047.56, 1),
        "M_p_astro_mjup": [round(M_p_mjup, 2), round(M_p_err_mjup, 2)],
        "a_p_au": round(float(a_tot_2), 3),
        "a_crit_au": round(a_crit, 3),
        "a_p_over_acrit": round(float(a_tot_2 / a_crit), 2),
        "phi_mut_deg_p16_50_84": [round(float(np.percentile(phi_mc, p)), 1) for p in (16, 50, 84)],
        "phot_n": len(gm),
        "phot_baseline_days": round(float(np.ptp(tg)), 2),
        "g_median": round(g_med, 4),
        "g_mad_mmag": round(g_mad * 1000.0, 2),
    }
    with open(os.path.join(HERE, "tatooine_results.json"), "w") as fw:
        json.dump(out, fw, indent=2)
    print(json.dumps(out, indent=2))
    return out, t_rv, v_rv, e_rv, P1, T01, e1, w1, K1, gam


if __name__ == "__main__":
    main()
