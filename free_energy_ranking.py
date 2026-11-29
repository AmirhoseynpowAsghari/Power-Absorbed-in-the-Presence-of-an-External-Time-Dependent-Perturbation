import sys
import os
import json
import numpy as np
from scipy.optimize import fsolve, brentq

REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(REPO_ROOT, "project", "sc_params"))
sys.path.insert(0, os.path.join(REPO_ROOT, "project", "ultrasonic"))

import kgrid
import solvers
import parameters_tc
from parameters_tc import T as T_DEF, Nk_DEF

def compute_free_energy(root, Nk=Nk_DEF, beta=1.0/parameters_tc.T):
    U, Dt, n, V_SO, T = root['U'], root['Delta_t'], root['n'], root['V_SO'], root['T']
    D0, DS, mu = root['D0'], root['DS'], root['mu']
    eps, term = kgrid.build_kgrid(V_SO, U, Dt, Nk=Nk)
    eps_flat = eps.ravel()
    N_total = eps_flat.size
    weight = 1.0 / (Nk * Nk)
    b = DS / 4.0
    Dbar_flat = D0 - b * eps_flat
    xi_flat = eps_flat - mu
    E_flat = np.hypot(xi_flat, Dbar_flat)
    beta_E = np.clip(beta * E_flat, -700, 700)
    f = 1.0 / (1.0 + np.exp(beta_E))
    g_flat = (1.0 - 2.0 * f) / (2.0 * E_flat)
    term1 = xi_flat - E_flat + (Dbar_flat**2) * g_flat
    log_1_minus_f = -np.log1p(np.exp(-beta_E))
    term2 = (2.0 / (beta * N_total)) * np.sum(log_1_minus_f)
    f_mf = weight * np.sum(term1) + term2
    n_calc = weight * np.sum(1.0 - (xi_flat / E_flat) * np.tanh(beta_E / 2.0))
    return f_mf, n_calc

if __name__ == "__main__":
    U, Dt, n_target, V_SO, T = 95.0, 4.5, 1.885, 0.8, 0.1
    beta = 1.0 / T
    print(f"Computing free energy ranking for U={U}, Dt={Dt}, n={n_target}, V_SO={V_SO}, T={T}")
    eps_flat, term_flat = kgrid.build_kgrid(V_SO, U, Dt, Nk=Nk_DEF)
    def find_mu_normal_local(n_target, beta_val, epsilon_ks):
        epsilon_ks = np.asarray(epsilon_ks, dtype=float)
        if np.isinf(beta_val):
            if n_target == 0.0: return float(np.min(epsilon_ks) - 1e-12)
            if n_target == 2.0: return float(np.max(epsilon_ks) + 1e-12)
            return float(np.quantile(epsilon_ks, n_target / 2.0))
        def eq(mu):
            x = np.clip(beta_val * (epsilon_ks - mu) / 2.0, -350.0, 350.0)
            return 1.0 - float(np.tanh(x).mean()) - n_target
        margin = max(15.0, 20.0 / beta_val)
        lo, hi = float(np.min(epsilon_ks) - margin), float(np.max(epsilon_ks) + margin)
        return float(brentq(eq, lo, hi, xtol=1e-12))
    def residual_system(x, n_target, beta_val, eps_flat, term_flat):
        D0, DS, mu = x
        b = DS / 4.0
        Dbar = D0 - b * eps_flat
        xi = eps_flat - mu
        E = np.hypot(xi, Dbar)
        beta_E = np.clip(beta_val * E, -700, 700)
        tanh_f = np.tanh(beta_E / 2.0)
        g_E = tanh_f / (2.0 * E)
        Ntot = float(eps_flat.size // 2)
        weight = 1.0 / (Nk_DEF * Nk_DEF)
        r1 = D0 + weight * np.sum(term_flat * Dbar * g_E)
        r2 = DS + weight * np.sum(8.0 * Dt * Dbar * g_E)
        r3 = weight * np.sum((xi / E) * tanh_f) - (1.0 - n_target)
        return [r1, r2, r3]
    beta_solve = 1.0 / T if T > 0 else 100.0
    mu_N = find_mu_normal_local(n_target, beta_solve, eps_flat)
    roots = [dict(D0=0.0, DS=0.0, mu=mu_N, V_SO=V_SO, U=U, Delta_t=Dt, n=n_target, T=T, label="normal")]
    seeds = [(2.0, -4.0, mu_N), (0.5, -1.0, mu_N), (4.0, -8.0, mu_N)]
    for D0_seed, DS_seed, mu_seed in seeds:
        try:
            def res_func(x):
                return residual_system(x, n_target, beta_solve, eps_flat, term_flat)
            sol = fsolve(res_func, [D0_seed, DS_seed, mu_seed], xtol=1e-6, maxfev=1000)
            D0_sol, DS_sol, mu_sol = sol
            res = res_func(sol)
            res_norm = np.linalg.norm(res)
            if res_norm < 1e-4:
                root_info = dict(D0=D0_sol, DS=DS_sol, mu=mu_sol, V_SO=V_SO, U=U, Delta_t=Dt, n=n_target, T=T, label=f"SC_seed_{D0_seed}_{DS_seed}")
                is_dup = False
                for r in roots:
                    if abs(r['D0'] - D0_sol) < 1e-3 and abs(r['DS'] - DS_sol) < 1e-3 and abs(r['mu'] - mu_sol) < 1e-3:
                        is_dup = True
                        break
                if not is_dup:
                    roots.append(root_info)
        except Exception as e:
            pass
    print("\n--- Free Energy Ranking (F = Omega + mu * n) ---")
    results = []
    for r in roots:
        f_mf, n_calc = compute_free_energy(r, Nk=Nk_DEF, beta=beta)
        results.append(dict(root=r, F=f_mf, n_calc=n_calc))
        edge = solvers.bare_band_window(V_SO)[1]
        status = "OUT" if abs(r['mu']) > edge else "IN"
        print(f"Root: {r['label']:<20} | F/N = {f_mf:.8f} | n_calc = {n_calc:.6f} | mu = {r['mu']:.4f} | band_edge = {edge:.4f} ({status})")
    results.sort(key=lambda x: x['F'])
    print("\n--- Ranking ---")
    for i, res in enumerate(results):
        status = "WINNER" if i == 0 else ""
        print(f"{i+1}. {res['root']['label']:<20} | F/N = {res['F']:.8f} | mu = {res['root']['mu']:.4f} | n_calc = {res['n_calc']:.6f} {status}")
    with open("free_energy_ranking_results.json", "w") as fh:
        json.dump(results, fh, indent=2)
    print("\nResults saved to free_energy_ranking_results.json")
