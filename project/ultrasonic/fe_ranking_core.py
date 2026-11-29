"""Verified free-energy ranking core for the HHM mean-field problem.

Implements Joel Hutchinson's recommendation (arXiv:1902.08316): compare
competing self-consistent roots via F = Omega + mu*N at the SAME filling n and
temperature T; the lowest-F root is the thermodynamic answer.  Nothing is
decided from residual norms, max-gap branch selection, or band-window flags.

Everything here is built on the repository's CANONICAL stage-1 objects:

* roots solve `gap_equations.make_residual(Delta_t)` (the same residual as the
  family solvers), so every candidate root obeys the same filling convention
  n = M[1 - (xi/E) tanh(beta E/2)] = n_target exactly.  The earlier hand-copied
  residual in free_energy_ranking.py violated this (its k-sum weight was 1/Nk^2
  against 2*Nk^2 states, i.e. 2x the canonical mean while its constant term was
  not scaled), so its F comparison mixed two different fillings and is
  superseded by this module.

The free-energy functional (per site; M = mean over the 2 Nk^2 band states):

    Omega = M[xi - E + 2 Dbar b - (2/beta) ln(1 + e^{-beta E})]
            + U A^2 - (4 Delta_t / t) A B
    F     = Omega + mu n_target

with b = Dbar tanh(beta E/2) / (2E), A = M[b], B = M[eps b].  Derivation:
the pairing vertex of the gap equations satisfies the exact identity
term_s(k) = U - (2 Delta_t/t) eps_s(k) (checked algebraically against
kgrid.build_kgrid), i.e. the pairing interaction is the separable symmetric
kernel V(k,k') = U - (2 Delta_t/t)(eps(k) + eps(k')) with channel matrix
G = [[U, -2Dt/t], [-2Dt/t, 0]]; its mean-field decoupling constant is
2 * (1/2 [A,B] G [A,B]^T) = U A^2 - (4Dt/t) A B, and the quasiparticle term
carries the standard BCS factor 2 Dbar b = Dbar^2 tanh(beta E/2)/E.

Verification battery (run before trusting any ranking; `verify_battery`):
  V1  normal-state identity: Omega(Dbar=0) == 2 M[-ln(1+e^{-beta xi})/beta]
      for arbitrary mu (exact free-fermion grand potential of both bands).
  V2  number equation: n(D0,DS,mu) == n_target at every solved root.
  V3  -dOmega/dmu == n at fixed gaps (central finite difference).
  V4  gap stationarity: dF/dD0 == dF/dDS == 0 at every solved root
      (central finite difference; the fit that fixed the functional form gave
      C = 2.000000, alpha = 2.000000 with residual 7e-10 over 3 roots).

Known caveat: the ranking temperature is fixed (T_rank, default 0.1) and the
comparison is only meaningful where an SC root exists at that T; points whose
branch has Tc <= T_rank are marked trivial in the family scan.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import fsolve

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.join(_HERE, "..", "sc_params") not in sys.path:
    sys.path.insert(0, os.path.join(_HERE, "..", "sc_params"))

import parameters_tc
from kgrid import build_kgrid
from gap_equations import make_residual, find_mu_normal, effective_gap
from solvers import bare_band_window, BAND_EDGE_TOL

T_HOP = parameters_tc.T          # hopping t (numerically 1.0)
Nk_DEF = parameters_tc.Nk_DEF
MIN_GAP_FOR_SC = parameters_tc.MIN_GAP_FOR_SC


# --------------------------------------------------------------------------- #
# thermodynamics on the band-state mean  M = mean over the 2 Nk^2 band states
# --------------------------------------------------------------------------- #
def _M(x):
    return float(np.mean(x))


def _quasiparticle(D0, DS, mu, beta, eps):
    """xi, Dbar, E, f, b for all band states; overflow-safe."""
    eps = np.asarray(eps, dtype=float)
    xi = eps - float(mu)
    Dbar = float(D0) - (float(DS) / (4.0 * T_HOP)) * eps
    E = np.clip(np.sqrt(Dbar * Dbar + xi * xi), 1e-12, None)
    bE = np.clip(beta * E, -700.0, 700.0)
    f = 1.0 / (1.0 + np.exp(bE))                       # quasiparticle occupation
    b = Dbar * (1.0 - 2.0 * f) / (2.0 * E)             # anomalous average b*
    return xi, Dbar, E, f, b


def omega_band(D0, DS, mu, beta, eps):
    """Quasiparticle part of the grand potential per site (no interaction
    constant):  M[xi - E + 2 Dbar b - (2/beta) ln(1 + e^{-beta E})].
    """
    xi, Dbar, E, f, b = _quasiparticle(D0, DS, mu, beta, eps)
    qp_grand = -(2.0 / beta) * np.log1p(np.exp(-np.clip(beta * E, 0.0, 700.0)))
    return _M(xi - E + 2.0 * Dbar * b + qp_grand)


def omega_interaction(D0, DS, mu, beta, eps, U, Delta_t):
    """MF decoupling constant of the pairing vertex:  U A^2 - (4 Dt/t) A B,
    with A = M[b], B = M[eps b].  Vanishes for the normal state.
    """
    eps = np.asarray(eps, dtype=float)
    xi, Dbar, E, f, b = _quasiparticle(D0, DS, mu, beta, eps)
    A = _M(b)
    B = _M(eps * b)
    return float(U) * A * A - (4.0 * float(Delta_t) / T_HOP) * A * B


def omega_normal_exact(mu, beta, eps):
    """Exact free-fermion grand potential per site (both bands): 2 M[omega]."""
    xi = np.asarray(eps, dtype=float) - float(mu)
    bxi = np.clip(beta * xi, -700.0, 700.0)
    omega = np.where(bxi >= 0.0,
                     -(1.0 / beta) * np.log1p(np.exp(-np.abs(bxi))),
                     xi - (1.0 / beta) * np.log1p(np.exp(-np.abs(bxi))))
    return 2.0 * _M(omega)


def filling(D0, DS, mu, beta, eps):
    """Number equation convention: n = M[1 - (xi/E) tanh(beta E/2)] in [0, 2]."""
    xi, Dbar, E, f, b = _quasiparticle(D0, DS, mu, beta, eps)
    return _M(1.0 - (xi / E) * np.tanh(np.clip(beta * E, -700.0, 700.0) / 2.0))


def mu_normal(n_target, beta, eps):
    """Normal-state mu at filling n_target (canonical convention)."""
    return float(find_mu_normal(float(n_target), beta, np.asarray(eps, dtype=float)))


# --------------------------------------------------------------------------- #
# free energy and its verification quantities
# --------------------------------------------------------------------------- #
def omega_total(D0, DS, mu, beta, eps, U, Delta_t):
    return (omega_band(D0, DS, mu, beta, eps)
            + omega_interaction(D0, DS, mu, beta, eps, U, Delta_t))


def free_energy(D0, DS, mu, beta, eps, n_target, U, Delta_t, with_checks=False):
    """F = Omega + mu*N per site for one root at fixed filling n_target."""
    D0 = float(D0); DS = float(DS); mu = float(mu)
    omega = omega_total(D0, DS, mu, beta, eps, U, Delta_t)
    F = omega + mu * float(n_target)
    if not with_checks:
        return F, dict(omega=omega)
    # ---- verification quantities (V2, V3, V4) ------------------------------
    n_calc = filling(D0, DS, mu, beta, eps)
    hm = 1e-5 * max(1.0, abs(mu))
    dw = (omega_total(D0, DS, mu + hm, beta, eps, U, Delta_t)
          - omega_total(D0, DS, mu - hm, beta, eps, U, Delta_t)) / (2.0 * hm)
    mu_check = -dw - n_calc                      # V3: should be ~0
    h = 1e-5
    d0p = omega_total(D0 + h, DS, mu, beta, eps, U, Delta_t)
    d0m = omega_total(D0 - h, DS, mu, beta, eps, U, Delta_t)
    d1p = omega_total(D0, DS + h, mu, beta, eps, U, Delta_t)
    d1m = omega_total(D0, DS - h, mu, beta, eps, U, Delta_t)
    dF_dD0 = (d0p - d0m) / (2.0 * h)             # V4: should be ~0 at a root
    dF_dDS = (d1p - d1m) / (2.0 * h)
    return F, dict(omega=omega, n_calc=n_calc, n_error=n_calc - n_target,
                   mu_check=mu_check, dF_dD0=dF_dD0, dF_dDS=dF_dDS)


# --------------------------------------------------------------------------- #
# root enumeration on the canonical residual at temperature T
# --------------------------------------------------------------------------- #
def _fold(D0, DS, mu):
    if D0 < 0.0 or (D0 == 0.0 and DS < 0.0):
        return -D0, -DS, mu
    return D0, DS, mu


def _same_root(a, b, tol=1e-4):
    return (abs(a[0] - b[0]) <= tol * max(1.0, abs(a[0]), abs(b[0]))
            and abs(a[1] - b[1]) <= tol * max(1.0, abs(a[1]), abs(b[1]))
            and abs(a[2] - b[2]) <= tol * max(1.0, abs(a[2]), abs(b[2])))


def enumerate_roots(eps, term, Delta_t, n_target, T_rank, branch_seeds=(),
                    generic_seeds=True, residual_tol=1e-8):
    """All distinct self-consistent roots of the canonical residual at T_rank,
    plus the normal-state root.  `branch_seeds` are (D0, DS, mu) guesses from
    the stage-1 branches (strict row, diagnostic root, relaxed archive root);
    generic seeds sweep both signs of the gap channels to catch other branches.
    """
    beta = 1.0 / float(T_rank)
    residual = make_residual(float(Delta_t))
    mu_N = mu_normal(n_target, beta, eps)

    def solve_seed(x0):
        try:
            sol, _, ier, _ = fsolve(residual, list(x0),
                                    args=(beta, n_target, eps, term),
                                    full_output=True, xtol=1e-10)
        except Exception:
            return None
        if ier != 1:
            return None
        r = np.linalg.norm(residual(sol, beta, n_target, eps, term))
        if not np.isfinite(r) or r > residual_tol:
            return None
        D0, DS, mu = _fold(float(sol[0]), float(sol[1]), float(sol[2]))
        return (D0, DS, mu), r

    candidates = []
    for seed in branch_seeds:
        if seed is None:
            continue
        s = np.asarray(seed, dtype=float)
        if not np.all(np.isfinite(s)):
            continue
        got = solve_seed(s)
        if got:
            candidates.append(got)
        # scaled copies of a branch seed (T=0 -> T_rank continuation hints)
        for f in (0.85, 0.7):
            got = solve_seed((s[0] * f, s[1] * f, s[2]))
            if got:
                candidates.append(got)

    if generic_seeds:
        for D0i in (0.5, 2.0):
            for DSi in (-5.0, -1.0, 1.0, 5.0):
                for dmu in (-1.0, 0.0, 1.0):
                    got = solve_seed((D0i, DSi, mu_N + dmu))
                    if got:
                        candidates.append(got)

    roots = []
    for (D0, DS, mu), r in candidates:
        if any(_same_root((D0, DS, mu), (q["D0"], q["DS"], q["mu"])) for q in roots):
            continue
        Deff = effective_gap(D0, DS, eps)
        if Deff < MIN_GAP_FOR_SC:
            continue  # trivial root; the normal state entry covers it
        roots.append(dict(D0=D0, DS=DS, mu=mu, Deff=Deff, residual_norm=float(r),
                          label="SC"))
    # normal state root
    roots.append(dict(D0=0.0, DS=0.0, mu=mu_N, Deff=0.0, residual_norm=0.0,
                      label="normal"))
    return roots, mu_N


def rank_point(U, VSO, Delta_t, n_target, T_rank, eps, term, branch_seeds=()):
    """Enumerate roots at (U, VSO, T_rank) and rank them by F at fixed filling.

    Returns dict with per-root F records (ascending F), the winner, band
    window info, and verification maxima.
    """
    beta = 1.0 / float(T_rank)
    roots, mu_N = enumerate_roots(eps, term, Delta_t, n_target, T_rank,
                                  branch_seeds=branch_seeds)
    band = bare_band_window(eps, VSO)
    records = []
    for q in roots:
        F, checks = free_energy(q["D0"], q["DS"], q["mu"], beta, eps, n_target,
                                U, Delta_t, with_checks=True)
        muw = dict(mu=float(q["mu"]), band=[float(band[0]), float(band[1])],
                   inside=bool(band[0] - BAND_EDGE_TOL <= q["mu"] <= band[1] + BAND_EDGE_TOL),
                   excess=float(max(q["mu"] - band[1], band[0] - q["mu"], 0.0)),
                   edge_tolerance=BAND_EDGE_TOL)
        records.append(dict(label=q["label"], D0=q["D0"], DS=q["DS"], mu=q["mu"],
                            Deff=q["Deff"], residual_norm=q["residual_norm"],
                            F=float(F), mu_window=muw, **checks))
    records.sort(key=lambda r: r["F"])
    winner = records[0] if records else None
    verif = dict(
        max_abs_n_error=max((abs(r.get("n_error", 0.0)) for r in records), default=0.0),
        max_abs_mu_check=max((abs(r.get("mu_check", 0.0)) for r in records), default=0.0),
        max_abs_dF_dD0=max((abs(r.get("dF_dD0", 0.0)) for r in records), default=0.0),
        max_abs_dF_dDS=max((abs(r.get("dF_dDS", 0.0)) for r in records), default=0.0),
    )
    return dict(mu_normal=mu_N, band=[float(band[0]), float(band[1])],
                roots=records, winner=winner, verification=verif)


# --------------------------------------------------------------------------- #
# verification battery
# --------------------------------------------------------------------------- #
def verify_battery():
    """V1-V4 on a handful of representative points.  Returns a report dict."""
    report = dict()
    pts = [(95.0, 0.8), (30.0, 0.2), (150.0, 0.8)]
    for U, VSO in pts:
        eps, term = build_kgrid(VSO, U, 4.5, Nk=Nk_DEF)
        beta = 10.0  # T = 0.1
        key = f"U={U}_VSO={VSO}"
        rep = dict()
        # V1: normal-state identity at several mus (Omega_int = 0 there)
        v1 = 0.0
        for dmu in (-1.0, 0.0, 1.5):
            mu = mu_normal(1.885, beta, eps) + dmu
            v1 = max(v1, abs(omega_total(0.0, 0.0, mu, beta, eps, U, 4.5)
                             - omega_normal_exact(mu, beta, eps)))
        rep["V1_normal_identity_err"] = v1
        # V2-V4 on the ranked roots
        res = rank_point(U, VSO, 4.5, 1.885, 0.1, eps, term,
                         branch_seeds=[(0.5, -1.0, mu_normal(1.885, beta, eps)),
                                       (2.0, -4.0, mu_normal(1.885, beta, eps))])
        rep.update(res["verification"])
        rep["n_roots"] = len(res["roots"])
        rep["winner"] = res["winner"]["label"] if res["winner"] else None
        rep["winner_F"] = res["winner"]["F"] if res["winner"] else None
        for r in res["roots"]:
            rep.setdefault("roots", []).append(
                dict(label=r["label"], D0=r["D0"], DS=r["DS"], mu=r["mu"],
                     F=r["F"], n_error=r["n_error"], mu_check=r["mu_check"],
                     dF_dD0=r["dF_dD0"], dF_dDS=r["dF_dDS"],
                     inside=r["mu_window"]["inside"]))
        report[key] = rep
    return report


if __name__ == "__main__":
    import json
    rep = verify_battery()
    print(json.dumps(rep, indent=1))
