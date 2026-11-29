#!/usr/bin/env python3
"""Regenerate the W/W_N parameter-family figures with strict bare-band admissibility
AND free-energy ranking (Joel Hutchinson's recommendation, arXiv:1902.08316).

At every family point (U, V_SO) the self-consistent roots of the CANONICAL
stage-1 residual are enumerated at T=0.1 and ranked by
    F = Omega + mu N   at fixed filling n = 1.885,
with the numerically verified functional of fe_ranking_core (V1-V4 pass at
machine precision).  The strict policy keeps only roots whose mu lies inside
the analytic Rashba band; this script determines, for every root the strict
policy REMOVES, whether it is nevertheless the thermodynamic winner:

* removed_root_physical  -- the F-winning root is out-of-band (the strict
  policy drops the physical answer); its W/W_N curve is RESTORED in the
  figures from the relaxed archive when the winner is the archived branch
  (dashed orange curves), otherwise the point is counted in the annotations
  and recorded in the JSON.
* kept_root_metastable   -- the strict policy keeps an in-band SC root but a
  different root (usually the normal state) has lower F at T=0.1; the kept
  curve is marked with open orange squares.

The strict-policy rows themselves are REUSED from
results/strict_policy/strict_family_data.json (already re-solved strictly);
relaxed curves come from results/uvso_families.json / delta_families.json.
New outputs go to results/strict_policy_fe and figures/strict_policy_fe.

Run from repo root:
    ./.venv/bin/python project/ultrasonic/regenerate_strict_family_figures_fe.py
"""
from __future__ import annotations

import datetime as dt
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "sc_params"))

import fe_ranking_core as fe
import make_uvso_families as uv
import make_delta_families as delta
from kgrid import build_kgrid

OUT_DIR = os.path.join(HERE, "results", "strict_policy_fe")
FIG_DIR = os.path.join(HERE, "figures", "strict_policy_fe")
CKPT_DIR = os.path.join(OUT_DIR, "checkpoints")
STRICT_DATA = os.path.join(HERE, "results", "strict_policy", "strict_family_data.json")
RELAXED_UV = os.path.join(HERE, "results", "uvso_families.json")
RELAXED_DELTA = os.path.join(HERE, "results", "delta_families.json")

N_FILL = 1.885
DELTA_T = 4.5
NK_STAGE1 = 80
T_RANKING = 0.1


# --------------------------------------------------------------------------- #
# FE ranking worker (per unique (U, VSO) family point)
# --------------------------------------------------------------------------- #
def _ckpt_path(U, VSO):
    return os.path.join(CKPT_DIR, f"fe_U{U:g}_V{VSO:g}.json")


def _branch_seeds_from_rows(U, VSO, strict_rows, relaxed_rows):
    seeds = []
    for tag, rows in (("strict", strict_rows), ("relaxed", relaxed_rows)):
        for r in rows:
            if float(r["U"]) != U or float(r["VSO"]) != VSO:
                continue
            if r.get("Tc", 0.0) and r.get("D0_0") is not None:
                seeds.append((tag, (float(r["D0_0"]), float(r["DS_0"]),
                                    float(r["mu_0"]))))
            diag = r.get("diagnostic_unrestricted")
            if diag and diag.get("mu_0") is not None:
                seeds.append(("diagnostic", (float(diag["D0_0"]),
                                             float(diag["DS_0"]),
                                             float(diag["mu_0"]))))
    return seeds


def _tag_root(root, seeds):
    """Which stage-1 branches (strict / relaxed / diagnostic) continue to this
    T_rank root?  A seed maps to the root nearest to its scaled copy."""
    tags = []
    for tag, (D0, DS, mu) in seeds:
        for scale in (1.0, 0.9, 0.8, 0.7):
            if (abs(root["D0"] - scale * D0) <= 0.25 * max(1.0, abs(D0))
                    and abs(root["DS"] - scale * DS) <= 0.25 * max(1.0, abs(DS))
                    and abs(root["mu"] - mu) <= 0.35 * max(1.0, abs(mu))):
                tags.append(tag)
                break
    return sorted(set(tags))


def _solve_fe_point(task):
    U, VSO, seeds = task
    ck = _ckpt_path(U, VSO)
    if os.path.exists(ck):
        try:
            with open(ck, encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            pass
    eps, term = build_kgrid(VSO, U, DELTA_T, Nk=NK_STAGE1)
    seed_list = [s for _, s in seeds]
    res = fe.rank_point(U, VSO, DELTA_T, N_FILL, T_RANKING, eps, term,
                        branch_seeds=seed_list)
    for r in res["roots"]:
        r["branches"] = _tag_root(r, seeds) if r["label"] == "SC" else []
    winner = res["winner"]
    w_out = bool(winner and winner["label"] == "SC"
                 and not winner["mu_window"]["inside"])
    strict_seed = any(tag == "strict" for tag, _ in seeds)
    strict_alive = any(r["label"] == "SC" and "strict" in r["branches"]
                       for r in res["roots"])
    winner_is_kept = bool(winner and winner["label"] == "SC"
                          and "strict" in winner["branches"])
    out = dict(U=float(U), VSO=float(VSO), T_rank=T_RANKING,
               mu_normal=res["mu_normal"], band=res["band"],
               roots=res["roots"], winner=winner,
               removed_root_physical=bool(w_out),
               kept_root_metastable=bool(strict_seed and strict_alive
                                         and not winner_is_kept),
               fe_trivial_comparison=bool(strict_seed and not strict_alive),
               archived_branch_winner=bool(winner and winner["label"] == "SC"
                                           and ("relaxed" in winner["branches"]
                                                or "diagnostic" in winner["branches"])),
               verification=res["verification"])
    os.makedirs(CKPT_DIR, exist_ok=True)
    tmp = ck + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, allow_nan=False)
    os.replace(tmp, ck)
    return out


# --------------------------------------------------------------------------- #
# figures
# --------------------------------------------------------------------------- #
def _merge_flags(row, fe_point):
    """Attach the FE verdict of the (U, VSO) point to a strict family row."""
    if fe_point is None:
        return row
    row = dict(row)
    row["fe_winner"] = fe_point["winner"]["label"] if fe_point["winner"] else None
    row["fe_winner_F"] = fe_point["winner"]["F"] if fe_point["winner"] else None
    row["fe_roots"] = fe_point["roots"]
    row["removed_root_physical"] = fe_point["removed_root_physical"]
    row["kept_root_metastable"] = fe_point["kept_root_metastable"]
    row["fe_archived_branch_winner"] = fe_point["archived_branch_winner"]
    row["fe_trivial_comparison"] = fe_point.get("fe_trivial_comparison", False)
    row["fe_verification"] = fe_point["verification"]
    row["fe_T_rank"] = fe_point["T_rank"]
    return row


def _restore_curve(row, relaxed_row, n_fracs):
    """Curves to overlay when the removed root is the FE winner and matches the
    relaxed archive branch.  n_fracs guards against mixing the 5-point UV grid
    with the 30-point delta grid for the same (U, V_SO)."""
    if not (row.get("removed_root_physical") and row.get("fe_archived_branch_winner")
            and relaxed_row):
        return None
    ratio = relaxed_row.get("ratio")
    if not ratio or len(ratio) != n_fracs:
        return None
    if not any(y is not None for y in ratio):
        return None
    return ratio


def _plot_uvso(data, relaxed_index, panels, panel_kind, x_kind, filename, title):
    cmap = plt.get_cmap("viridis")
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 7.4), squeeze=False)
    fracs = uv.FRACS
    for i, pv in enumerate(panels):
        ax = axes[i // 3, i % 3]
        restored_here = 0
        meta_here = 0
        for j, frac in enumerate(fracs):
            col = cmap(0.05 + 0.9 * j / (len(fracs) - 1))
            rows = sorted((r for r in data if r[panel_kind] == pv), key=lambda r: r[x_kind])
            xs = [float(r[x_kind]) for r in rows]
            ys = [r["ratio"][j] if r.get("Tc", 0.0) > 0 and r.get("ratio") else np.nan
                  for r in rows]
            if xs:
                ax.plot(xs, ys, "-", lw=1.4, color=col,
                        label=f"$T/T_c$={frac:g}" if j == 0 else "")
                ax.set_xlim(min(xs), max(xs))
                small = [(x, y) for x, y, r in zip(xs, ys, rows)
                         if np.isfinite(y) and float(r.get("D0_0", 1.0)) < 0.05]
                if small:
                    ax.plot([p[0] for p in small], [p[1] for p in small], "s", ms=2.8,
                            mfc="none", mec="tab:red", mew=0.8, ls="none")
            # restored removed-physical curves (dashed orange, from relaxed archive)
            restored_xy = []
            for x, r in zip(xs, rows):
                key = (float(r["U"]), float(r["VSO"]))
                rr = _restore_curve(r, relaxed_index.get(key), len(fracs))
                if rr is None:
                    continue
                y = rr[j] if j < len(rr) else None
                if y is None or not np.isfinite(float(y)):
                    continue
                restored_xy.append((x, float(y)))
            if restored_xy:
                restored_xy.sort()
                rx = [p[0] for p in restored_xy]
                ry = [p[1] for p in restored_xy]
                ax.plot(rx, ry, "--", lw=1.3, color="tab:orange",
                        label="restored: FE-winning root removed by strict"
                        if (j == 0 and i == 0) else "")
                ax.plot(rx, ry, "s", ms=4.5, mfc="tab:orange", mec="tab:orange",
                        ls="none")
                restored_here += len(restored_xy)
            # kept-metastable markers (open orange squares on strict curves)
            for x, y, r in zip(xs, ys, rows):
                if np.isfinite(y) and r.get("kept_root_metastable"):
                    ax.plot([x], [y], "s", ms=4.5, mfc="none", mec="tab:orange",
                            mew=1.4, ls="none",
                            label="strict root metastable at $T=0.1$"
                            if (j == 0 and meta_here == 0 and i == 0) else "")
                    meta_here += 1
        kl = "$U/t$" if x_kind == "U" else "$V_{SO}/t$"
        pl = "$V_{SO}$" if panel_kind == "VSO" else "$U$"
        ax.set_xlabel(kl)
        ax.set_ylabel("$W/W_N$")
        ax.set_title(f"{pl} = {pv:g}", fontsize=10)
        ax.grid(alpha=0.3)
        subset = [r for r in data if r[panel_kind] == pv]
        if not any(float(r.get("Tc") or 0.0) > 0.0 and
                   any(y is not None and np.isfinite(float(y)) for y in r.get("ratio", []))
                   for r in subset):
            ax.set_ylim(0.0, 1.0)
        n_excluded = sum(float(r.get("Tc") or 0.0) <= 0.0 for r in subset)
        n_removed_phys = sum(bool(r.get("removed_root_physical")) for r in subset)
        n_meta = sum(bool(r.get("kept_root_metastable")) for r in subset)
        txt = []
        if n_excluded:
            txt.append(f"no strict SC root: {n_excluded}/{len(subset)}")
        if n_removed_phys:
            txt.append(f"removed root physical (FE): {n_removed_phys}/{len(subset)}")
        if n_meta:
            txt.append(f"kept root metastable: {n_meta}/{len(subset)}")
        if txt:
            ax.text(0.02, 0.98, "\n".join(txt), transform=ax.transAxes, va="top",
                    fontsize=7, color="tab:orange" if (n_removed_phys or n_meta) else "tab:red")

    leg = axes[1, 2]
    leg.axis("off")
    handles = [leg.plot([], [], "-", color=cmap(0.05 + 0.9 * j / (len(fracs) - 1)),
                        label=f"$T/T_c$={f:g}")[0] for j, f in enumerate(fracs)]
    handles.append(leg.plot([], [], "s", ms=4, mfc="none", mec="tab:red", ls="none",
                            label=r"$D_0(0)<0.05t$")[0])
    handles.append(leg.plot([], [], "s", ms=5, mfc="tab:orange", mec="tab:orange",
                            ls="none", label="restored: FE winner removed by strict")[0])
    handles.append(leg.plot([], [], "s", ms=5, mfc="none", mec="tab:orange", mew=1.4,
                            ls="none", label="strict root metastable at $T=0.1$")[0])
    leg.legend(handles=handles, loc="center", title="Strict + free-energy ranking")
    fig.suptitle(title, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out = os.path.join(FIG_DIR, filename)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out, flush=True)


def _plot_delta(data, relaxed_index, rows, row_kind, curve_kind, filename, title):
    cmap = plt.get_cmap("viridis")
    fig, axes = plt.subplots(len(rows), 2, figsize=(11.6, 3.1 * len(rows)),
                             sharex="col", squeeze=False)
    cvals = sorted({r[curve_kind] for r in data})
    for i, rv in enumerate(rows):
        for j, (xkey, xlabel) in enumerate((("frac", "$T/T_c$"),
                                            ("deffn", "$\\Delta_{eff}(T)/\\Delta_{eff}(0)$"))):
            ax = axes[i, j]
            for r in data:
                if r[row_kind] != rv:
                    continue
                if r.get("Tc", 0.0) > 0.0:
                    ci = cvals.index(r[curve_kind])
                    color = cmap(0.05 + 0.9 * ci / max(len(cvals) - 1, 1))
                    xx = np.asarray(r[xkey], dtype=float)
                    yy = np.asarray([np.nan if y is None else y for y in r["ratio"]],
                                    dtype=float)
                    ax.plot(xx, yy, "-o", ms=2.2, lw=1.2, color=color,
                            label=f"$U={r[curve_kind]:g}$" if curve_kind == "U"
                            else f"$V_{{SO}}={r[curve_kind]:g}$")
                    if r.get("kept_root_metastable"):
                        ax.plot(xx, yy, "s", ms=3.0, mfc="none", mec="tab:orange",
                                mew=1.2, ls="none")
                key = (float(r["U"]), float(r["VSO"]))
                if r.get("removed_root_physical") and r.get("fe_archived_branch_winner"):
                    rr = relaxed_index.get(key)
                    if rr and rr.get("ratio") and len(rr["ratio"]) == len(delta.FR_GRID):
                        ry = np.asarray([np.nan if y is None else y for y in rr["ratio"]],
                                        dtype=float)
                        rx = np.asarray(rr.get(xkey, r.get(xkey, [])), dtype=float)
                        if rx.size == ry.size and rx.size:
                            ax.plot(rx, ry, "--", lw=1.3, color="tab:orange")
                            ax.plot(rx, ry, "s", ms=2.6, mfc="tab:orange",
                                    mec="tab:orange", ls="none")
            ax.set_xlabel(xlabel)
            ax.set_ylabel("$W/W_N$" if j == 0 else "")
            if xkey == "deffn":
                ax.set_xlim(0.0, 1.02)
            ax.grid(alpha=0.3)
            if i == 0 and j == 0:
                ax.plot([], [], "--", color="tab:orange", lw=1.3,
                        label="restored: FE winner removed by strict")
                ax.plot([], [], "s", ms=4, mfc="none", mec="tab:orange", mew=1.2,
                        ls="none", label="strict root metastable at $T=0.1$")
                ax.legend(fontsize=7.2, ncol=2, loc="upper left")
        axes[i, 0].title.set_text(("$V_{SO}$" if row_kind == "VSO" else "$U$") + f" = {rv:g}")
        rows_here = [r for r in data if r[row_kind] == rv]
        no_sc = sum(float(r.get("Tc") or 0.0) <= 0.0 for r in rows_here)
        n_removed = sum(bool(r.get("removed_root_physical")) for r in rows_here)
        n_meta = sum(bool(r.get("kept_root_metastable")) for r in rows_here)
        msg = []
        if no_sc:
            msg.append(f"no strict SC root at {no_sc}/{len(rows_here)} curve sets")
        if n_removed:
            msg.append(f"removed physical: {n_removed}")
        if n_meta:
            msg.append(f"metastable kept: {n_meta}")
        if msg:
            axes[i, 1].text(0.98, 0.03, "; ".join(msg),
                            transform=axes[i, 1].transAxes, ha="right", va="bottom",
                            fontsize=7,
                            color="tab:orange" if (n_removed or n_meta) else "tab:red")
    fig.suptitle(title, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out = os.path.join(FIG_DIR, filename)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out, flush=True)


# --------------------------------------------------------------------------- #
def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(FIG_DIR, exist_ok=True)
    os.makedirs(CKPT_DIR, exist_ok=True)

    with open(STRICT_DATA, encoding="utf-8") as f:
        strict = json.load(f)
    relaxed_uv = json.load(open(RELAXED_UV, encoding="utf-8"))
    relaxed_delta = json.load(open(RELAXED_DELTA, encoding="utf-8"))
    relaxed_uv_index = {(float(r["U"]), float(r["VSO"])): r for r in relaxed_uv}
    relaxed_delta_index = {(float(r["U"]), float(r["VSO"])): r for r in relaxed_delta}
    # NOTE: UV rows carry the 5-point FRACS ratio grid, delta rows the 30-point
    # FR_GRID; the two archives overlap in (U, V_SO) and must not be merged.

    strict_uv_rows = strict["uvso_families"]
    strict_delta_rows = strict["delta_families"]
    all_rows = strict_uv_rows + strict_delta_rows
    tasks_pts = sorted({(float(r["U"]), float(r["VSO"])) for r in all_rows})
    tasks = [(U, VSO, _branch_seeds_from_rows(U, VSO, all_rows, relaxed_uv + relaxed_delta))
             for U, VSO in tasks_pts]
    n_cached = sum(1 for U, VSO, _ in tasks if os.path.exists(_ckpt_path(U, VSO)))
    print(f"strict + free-energy ranking over {len(tasks)} unique family points "
          f"({n_cached} cached in {CKPT_DIR})", flush=True)
    t0 = time.time()
    fe_points = {}
    if n_cached < len(tasks):
        with Pool(2) as pool:
            for k, res in enumerate(pool.imap_unordered(_solve_fe_point, tasks, chunksize=2), 1):
                fe_points[(res["U"], res["VSO"])] = res
                if k % 50 == 0 or k == len(tasks):
                    print(f"  ranked {k}/{len(tasks)} points "
                          f"({time.time() - t0:.0f}s elapsed)", flush=True)
    for U, VSO, _ in tasks:
        if (U, VSO) not in fe_points:
            fe_points[(U, VSO)] = _solve_fe_point((U, VSO, []))

    uv_out = [_merge_flags(r, fe_points.get((float(r["U"]), float(r["VSO"]))))
              for r in strict_uv_rows]
    delta_out = [_merge_flags(r, fe_points.get((float(r["U"]), float(r["VSO"]))))
                 for r in strict_delta_rows]

    n_removed_phys = sum(bool(r.get("removed_root_physical")) for r in uv_out + delta_out)
    n_meta = sum(bool(r.get("kept_root_metastable")) for r in uv_out + delta_out)
    n_trivial = sum(bool(p.get("fe_trivial_comparison")) for p in fe_points.values())
    verif = dict(
        max_abs_n_error=max(p["verification"]["max_abs_n_error"] for p in fe_points.values()),
        max_abs_mu_check=max(p["verification"]["max_abs_mu_check"] for p in fe_points.values()),
        max_abs_dF_dD0=max(p["verification"]["max_abs_dF_dD0"] for p in fe_points.values()),
        max_abs_dF_dDS=max(p["verification"]["max_abs_dF_dDS"] for p in fe_points.values()),
    )
    provenance = dict(
        stage="strict-policy family figure regeneration with free-energy ranking",
        policy="strict (rows reused from results/strict_policy/strict_family_data.json)",
        free_energy_ranking="F = Omega + mu N at fixed filling n=1.885, T_rank=0.1; "
                            "roots of the canonical gap_equations.make_residual; "
                            "Omega verified: normal-state identity exact, "
                            "-dOmega/dmu = n and dF/d(gaps) = 0 at every root "
                            f"(max |mu_check|={verif['max_abs_mu_check']:.2e}, "
                            f"max |dF|={max(verif['max_abs_dF_dD0'], verif['max_abs_dF_dDS']):.2e})",
        functional="Omega = M[xi - E + 2 Dbar b - (2/beta) ln(1+e^{-beta E})] "
                   "+ U A^2 - (4 Delta_t/t) A B,  A = M[b], B = M[eps b]",
        band_rule="analytic Rashba continuum band interval with 1e-8 t tolerance",
        stage1_Nk=NK_STAGE1, T_rank=T_RANKING, n_unique_stage1=len(tasks),
        n_uv_points=len(uv_out), n_delta_points=len(delta_out),
        n_removed_physical=n_removed_phys,
        n_trivial_comparison_no_sc_at_T_rank=n_trivial,
        n_kept_root_metastable=n_meta,
        verification_maxima=verif,
        interpretation="Removed out-of-band roots with F below every in-band/normal root "
                       "are restored in the figures (dashed orange) when the FE-winning "
                       "root continues the relaxed archive branch. Kept in-band roots that "
                       "are not the T=0.1 FE winner are marked metastable (open squares).",
        utc=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
    )
    output = dict(provenance=provenance,
                  fe_points={f"{U:g},{VSO:g}": p for (U, VSO), p in sorted(fe_points.items())},
                  uvso_families=uv_out, delta_families=delta_out)
    json_path = os.path.join(OUT_DIR, "strict_family_data_fe.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=1, allow_nan=False)
    print("wrote", json_path, flush=True)

    _plot_uvso(uv_out, relaxed_uv_index, list(uv.FAM_A_VSO), "VSO", "U",
               "WWN_vs_U_families_VSO_FE.png",
               "$W/W_N$ vs $U$: strict policy + free-energy ranking; "
               "$\\Delta_t=4.5t$, $n=1.885$, $T_{rank}=0.1$")
    _plot_uvso(uv_out, relaxed_uv_index, list(uv.FAM_B_U), "U", "VSO",
               "WWN_vs_VSO_families_U_FE.png",
               "$W/W_N$ vs $V_{SO}$: strict policy + free-energy ranking; "
               "$\\Delta_t=4.5t$, $n=1.885$, $T_{rank}=0.1$")
    _plot_delta(delta_out, relaxed_delta_index, list(delta.FAM1_VSO), "VSO", "U",
                "WWN_vs_TTc_and_Delta_Ufamilies_FE.png",
                "$W/W_N$ vs $T/T_c$ and normalized gap: strict + free-energy; curves by $U$")
    _plot_delta(delta_out, relaxed_delta_index, list(delta.FAM2_U), "U", "VSO",
                "WWN_vs_TTc_and_Delta_VSOfamilies_FE.png",
                "$W/W_N$ vs $T/T_c$ and normalized gap: strict + free-energy; curves by $V_{SO}$")

    summary = dict(provenance=provenance,
                   stage1_points=[dict(U=p["U"], VSO=p["VSO"],
                                       fe_winner=p["winner"]["label"] if p["winner"] else None,
                                       fe_winner_F=p["winner"]["F"] if p["winner"] else None,
                                       removed_root_physical=p["removed_root_physical"],
                                       kept_root_metastable=p["kept_root_metastable"],
                                       archived_branch_winner=p["archived_branch_winner"])
                                  for p in sorted(fe_points.values(),
                                                  key=lambda q: (q["U"], q["VSO"]))])
    with open(os.path.join(OUT_DIR, "strict_family_provenance_fe.json"), "w",
              encoding="utf-8") as f:
        json.dump(summary, f, indent=1, allow_nan=False)
    print(f"strict + FE regeneration finished in {time.time() - t0:.1f}s; "
          f"removed physical roots={n_removed_phys}; kept metastable={n_meta}; "
          f"verification maxima={verif}", flush=True)


if __name__ == "__main__":
    main()
