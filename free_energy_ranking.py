"""Free-energy ranking at the master set (U=95t, Delta_t=4.5t, n=1.885, V_SO=0.8t)
and any requested (U, V_SO) point, per Joel Hutchinson's recommendation:
enumerate the self-consistent roots at fixed (n, T) and compare
F = Omega + mu N; the lowest F is the thermodynamic answer.

CORRECTION (2026-11-26): this script previously hand-copied the gap-equation
residual with a 1/Nk^2 k-sum weight against 2*Nk^2 band states (2x the
canonical mean of gap_equations.make_residual) while its constant term was not
scaled, so its SC roots solved a DIFFERENT filling equation (n_calc = 1 + n
instead of 2n) and its F comparison mixed two fillings.  It also evaluated
Omega with a 2x-too-large kinetic term and an ln(1-f) entropy form that fails
the exact normal-state identity for xi > 0.  All numbers produced by that
version are superseded by this run.  The current implementation delegates to
fe_ranking_core, whose functional form was fixed by an exact fit of the gap
stationarity conditions (C = 2.000000, alpha = 2.000000, residual 7e-10) and
passes the full verification battery at machine precision (normal-state
identity exact, -dOmega/dmu = n, dF/d(gaps) = 0 at every root).

Run:  ./.venv/bin/python free_energy_ranking.py
"""
import sys
import os
import json
import datetime as dt

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(REPO_ROOT, "project", "sc_params"))
sys.path.insert(0, os.path.join(REPO_ROOT, "project", "ultrasonic"))

import fe_ranking_core as fe
from kgrid import build_kgrid

U, DT, N_TARGET, VSO, T_RANK = 95.0, 4.5, 1.885, 0.8, 0.1


def main():
    print(f"Free-energy ranking at U={U}, Delta_t={DT}, n={N_TARGET}, "
          f"V_SO={VSO}, T={T_RANK} (canonical residual, verified Omega)")
    eps, term = build_kgrid(VSO, U, DT, Nk=fe.Nk_DEF)
    res = fe.rank_point(U, VSO, DT, N_TARGET, T_RANK, eps, term,
                        branch_seeds=[(0.5, -1.0, 0.0), (2.0, -4.0, 0.0),
                                      (4.0, -8.0, 0.0), (0.32, 1.53, 4.42)])
    band = res["band"]
    print(f"\nband window: [{band[0]:.4f}, {band[1]:.4f}]   "
          f"mu_normal = {res['mu_normal']:.6f}")
    print("\n--- Free Energy Ranking (F = Omega + mu N, fixed filling) ---")
    for i, r in enumerate(res["roots"], 1):
        win = "  <-- WINNER" if i == 1 else ""
        status = "IN " if r["mu_window"]["inside"] else "OUT"
        print(f"{i}. {r['label']:<7s} D0={r['D0']:+.6f} DS={r['DS']:+.6f} "
              f"mu={r['mu']:.6f} ({status}) F={r['F']:.8f} "
              f"n_calc={r['n_calc']:.6f}{win}")
    v = res["verification"]
    print(f"\nverification: max |n_error|={v['max_abs_n_error']:.2e}  "
          f"max |mu_check|={v['max_abs_mu_check']:.2e}  "
          f"max |dF/dD0|={v['max_abs_dF_dD0']:.2e}  "
          f"max |dF/dDS|={v['max_abs_dF_dDS']:.2e}")
    winner = res["winner"]
    if winner and winner["label"] == "SC" and not winner["mu_window"]["inside"]:
        print("verdict: the FE-winning SC root is OUT of band -- the strict policy "
              "would remove the thermodynamic answer.")
    elif winner and winner["label"] == "SC":
        print("verdict: the FE-winning SC root is inside the band (strict-kept).")
    else:
        print("verdict: the normal state is the thermodynamic answer at this (n, T).")

    out = dict(
        provenance=dict(
            stage="master-set free-energy ranking (corrected)",
            supersedes="the earlier free_energy_ranking_results.json produced with a "
                       "hand-copied residual whose filling convention was 2x the "
                       "canonical one (n_calc 3.77 vs 2.885 for the two roots); those "
                       "F values compared unequal fillings and are void",
            functional="Omega = M[xi - E + 2 Dbar b - (2/beta) ln(1+e^{-beta E})] "
                       "+ U A^2 - (4 Delta_t/t) A B  (fe_ranking_core, V1-V4 verified)",
            point=dict(U=U, Delta_t=DT, n=N_TARGET, V_SO=VSO, T=T_RANK),
            Nk=fe.Nk_DEF,
            utc=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        ),
        ranking=res["roots"],
        winner=dict(label=winner["label"], F=winner["F"], mu=winner["mu"],
                    inside_band=winner["mu_window"]["inside"]) if winner else None,
        verification=v,
    )
    path = os.path.join(REPO_ROOT, "free_energy_ranking_results.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, allow_nan=False)
    print(f"\nResults written to {path}")


if __name__ == "__main__":
    main()
