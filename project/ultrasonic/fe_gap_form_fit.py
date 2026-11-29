"""Fit the free-energy functional form F = M[xi - E + C*Dbar*b] + qp
+ alpha*(1/2 U A^2 - (2 Dt/t) A B) + mu*n  at solved roots.

A = M[b], B = M[eps*b]; the interaction vertex identity
term_s(k) = U - (2 Dt/t) eps_s(k)  (exact for kgrid.build_kgrid) makes the
pairing interaction the separable symmetric kernel
V(k,k') = U - (2 Dt/t)(eps(k) + eps(k')), whose MF decoupling constant is
quadratic in the channel averages (A, B): 1/2 [A,B] G [A,B]^T with
G = [[U, -2 Dt/t], [-2 Dt/t, 0]] = 1/2 U A^2 - (2 Dt/t) A B.

Stationarity dF/dD0 = dF/dDS = 0 at every root is LINEAR in (C, alpha):
solve by least squares over several roots, then validate with the
mu-derivative check -dOmega/dmu = n (which was impossible for constant C
alone: the alpha-term's mu-dependence is exactly what cancels the mismatch).
"""
import sys, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "sc_params"))

import fe_ranking_core as core
from kgrid import build_kgrid

T_HOP = 1.0
DT = 4.5


def parts(D0, DS, mu, beta, eps, term):
    xi, Dbar, E, f, b = core._quasiparticle(D0, DS, mu, beta, eps)
    qp = -(2.0 / beta) * np.log1p(np.exp(-np.clip(beta * E, 0.0, 700.0)))
    A = core._M(b)
    B = core._M(eps * b)
    return xi, Dbar, E, f, b, qp, A, B


def make_omega(U, Dt=DT):
    tw = 2.0 * Dt / T_HOP

    def omega(D0, DS, mu, beta, eps, C, alpha):
        xi, Dbar, E, f, b, qp, A, B = parts(D0, DS, mu, beta, eps, None)
        qint = alpha * (0.5 * U * A * A - tw * A * B)
        return core._M(xi - E + C * Dbar * b + qp) + qint
    return omega


def fd(fun, D0, DS, mu, beta, eps, h=1e-5):
    d0 = (fun(D0 + h, DS, mu, beta, eps) - fun(D0 - h, DS, mu, beta, eps)) / (2 * h)
    d1 = (fun(D0, DS + h, mu, beta, eps) - fun(D0, DS - h, mu, beta, eps)) / (2 * h)
    return d0, d1


def main():
    rows = []
    for U, VSO in [(95.0, 0.8), (30.0, 0.2), (150.0, 0.8)]:
        eps, term = build_kgrid(VSO, U, DT, Nk=core.Nk_DEF)
        beta = 10.0
        res = core.rank_point(U, VSO, DT, 1.885, 0.1, eps, term,
                              branch_seeds=[(0.5, -1.0, 3.5), (2.0, -4.0, 3.5),
                                            (0.3, 0.6, 3.5), (4.0, -8.0, 3.5)])
        omega = make_omega(U)
        for r in res["roots"]:
            if r["label"] != "SC":
                continue
            D0, DS, mu = r["D0"], r["DS"], r["mu"]
            # linear structure: dF/dD0 = base + C*cpart + alpha*apart
            def o(C, alpha):
                return lambda d0, d1, m, b_, e_: omega(d0, d1, m, b_, e_, C, alpha)
            d0b, d1b = fd(o(0.0, 0.0), D0, DS, mu, beta, eps)      # base (xi - E + qp)
            d0c, d1c = fd(o(1.0, 0.0), D0, DS, mu, beta, eps)
            d0c = d0c - d0b; d1c = d1c - d1b                        # C column
            d0a, d1a = fd(o(0.0, 1.0), D0, DS, mu, beta, eps)
            d0a = d0a - d0b; d1a = d1a - d1a * 0 - d1b              # alpha column
            rows.append((U, VSO, D0, DS, mu, r["mu_window"]["inside"],
                         d0b, d1b, d0c, d1c, d0a, d1a))

    # least squares: for each row, base + C*colC + alpha*colA = 0 (2 eqs per root)
    Mx = []
    rhs = []
    for (U, VSO, D0, DS, mu, inside, d0b, d1b, d0c, d1c, d0a, d1a) in rows:
        Mx.append([d0c, d0a]); rhs.append(-d0b)
        Mx.append([d1c, d1a]); rhs.append(-d1b)
    Mx = np.asarray(Mx); rhs = np.asarray(rhs)
    sol, res_, rank, sv = np.linalg.lstsq(Mx, rhs, rcond=None)
    C_fit, alpha_fit = sol
    pred = Mx @ sol
    print(f"fit: C = {C_fit:.6f}   alpha = {alpha_fit:.6f}   residual = {np.abs(pred - rhs).max():.3e}")

    # validate mu-check with the fitted (C, alpha)
    for (U, VSO, D0, DS, mu, inside, *_ ) in rows:
        eps, term = build_kgrid(VSO, U, DT, Nk=core.Nk_DEF)
        beta = 10.0
        omega = make_omega(U)
        hm = 1e-5 * max(1.0, abs(mu))
        dmu = (omega(D0, DS, mu + hm, beta, eps, C_fit, alpha_fit)
               - omega(D0, DS, mu - hm, beta, eps, C_fit, alpha_fit)) / (2 * hm)
        mu_check = -dmu - core.filling(D0, DS, mu, beta, eps)
        print(f"U={U} VSO={VSO} D0={D0:.4f} DS={DS:.4f} mu={mu:.4f} in={inside} "
              f"mu_check={mu_check:+.3e}")


if __name__ == "__main__":
    main()
