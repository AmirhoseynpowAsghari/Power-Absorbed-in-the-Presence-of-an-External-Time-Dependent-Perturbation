# What Joel Hutchinson's reply means (for this repository)

**Status:** explanatory note; §6 documents the follow-up implementation (2026-11-26) in which
the free-energy ranking was added and the strict-policy family figures were modified
accordingly. Sections 1–5 predate that implementation and change no numbers of their own.
**Scope:** the email reply about chemical-potential roots outside the bare Rashba band, in the
context of [arXiv:1801.08988](https://arxiv.org/abs/1801.08988) (Hutchinson–Hirsch–Marsiglio,
"Enhancement of Superconducting $T_c$ due to the Spin-orbit Interaction", PRB 97, 184513 (2018)),
referring the reader to [arXiv:1902.08316](https://arxiv.org/abs/1902.08316) (Hutchinson–Marsiglio,
"Mixed temperature-dependent order parameters in the extended Hubbard model").

---

## 1. The one-paragraph answer

He is saying: **"outside the bare band" is not an error condition; "lowest free energy at fixed
density" is the only selection criterion.** In your calculation $\mu$ is not an input — it is a
Lagrange multiplier fixed by the number equation at the filling $n$ you chose. Once pairing is
strong, nothing in mean-field theory requires that $\mu$ lie between the bare (non-interacting)
band edges. What *is* required is that, among the several self-consistent roots your solver can
find at the same $(U,\Delta t,V_{SO},n,T)$, you pick the one that **globally minimizes the
Helmholtz free energy** $F=\Omega+\mu N$ at that same filling. Heuristics — $\mu$ inside the band,
largest gap, smallest residual, continuity from $T_c$, "the root the solver landed on" — are not
criteria. He also says he cannot verify your numbers (he no longer has the 2018 code), so his
reply is a statement of principle, **not a validation of the out-of-band roots in your outputs**.

---

## 2. Sentence by sentence

### "That work was done quite some time ago and I don't have the code to check now"
He cannot reproduce or audit your specific roots, parameters or `mu_window.inside` flags. Do not
cite this email as evidence that the 521 flagged out-of-band records in the relaxed-policy family
output are correct; it only says they are *not automatically impossible*.

### "it is absolutely possible that the chemical potential can renormalize to something outside the bands"
In HHM the bare spectrum is the two helicity branches

$$\epsilon_{{\bf k}s}=\epsilon_{\bf k}-2sV_{SO}\sqrt{\sin^2 k_x+\sin^2 k_y},\qquad s=\pm 1,$$

with continuum edges $\pm 4t\sqrt{1+V_{SO}^2/2t^2}$ — exactly what
`sc_params/solvers.py::bare_band_window` implements. But the self-consistent problem is

$$\text{gap equations (HHM 32–34)} \quad+\quad
n = 1-\frac{1}{2N}\sum_{{\bf k}s}\frac{\epsilon_{{\bf k}s}-\mu}{E_{{\bf k}s}}
\tanh\!\frac{\beta E_{{\bf k}s}}{2}\qquad\text{(HHM 38)},$$

with $E_{{\bf k}s}=\sqrt{(\epsilon_{{\bf k}s}-\mu)^2+|\bar\Delta_{{\bf k}s}|^2}$. Your
`gap_equations.py::make_residual` solves for $x=(\Delta^0,\Delta^s,\mu)$ — the third equation is
this number equation; `find_mu_normal` is only a **normal-state seed**.

Two distinct reasons $\mu$ can leave the bare-band interval:

1. **Pairing + fixed filling.** In the normal state at $T\to0$, $n(\mu)$ is a step function, so
   $0<n<2$ forces $\mu$ inside the band. With $\Delta\neq0$ the factor $(\epsilon-\mu)/E$ is a
   smooth function that saturates at $\pm1$: for $\mu$ well above the band top *every* state has
   $\xi<0$ and the filling approaches $n=2$ smoothly. So a strongly paired, nearly filled band can
   satisfy $n=1.885$ with $\mu>\epsilon_{\max}$. This is the same physics as the BCS–BEC crossover
   (Leggett): strong attraction drives $\mu$ below the band bottom, and the resulting state is a
   perfectly legitimate superfluid — it simply has **no Fermi surface**.
2. **Interaction-induced shifts.** Hartree–Fock / correlated-hopping self-energies renormalize the
   effective dispersion and hence $\mu$. The 2019 paper says this explicitly in a footnote in
   Appendix A: "These terms will renormalize the bandwidth and the chemical potential", while
   noting they are neglected in that paper. HHM likewise keep the pairing decoupling but drop
   six-fermion and HF pieces. Comparing an interacting $\mu$ to a *bare* band edge is therefore a
   diagnostic, not a consistency condition on the solution.

**Concrete illustration** (not a repository result — just the number equation above evaluated with
a *fixed*, non-self-consistent gap on the repo's midpoint grid $N_k=60$, $V_{SO}=0.8t$,
$\beta=100/t$, $n=1.885$; bare edge $=4.5957t$):

| fixed $(\Delta^0,\Delta^s)$ | $\mu/t$ solving $n=1.885$ | excess past band edge |
|---|---|---|
| $(0,0)$ — normal | 4.263 | 0 (inside, pinned near the top singularity) |
| $(0.5,-1)$ | 4.595 | 0 (still inside) |
| $(2,-4)$ | 7.917 | 3.32 $t$ |
| $(4,-8)$ | 13.117 | 8.52 $t$ |

At the *same* filling, a gap of order $t$ pushes $\mu$ several $t$ past the bare edge — the same
order of magnitude as the out-of-band roots recorded in `CORRECTION_LOG.md` §4/D1
($\mu\approx4.8$–$8.5t$ at low $U$, $\mu\approx35t$ at $U=-75t$). With the strong gap held fixed,
varying $n$ gives $\mu$ inside the band for $n=0.2\ldots1.7$ and outside only as $n\to2$
($n=1.885\to7.92t$, $1.95\to12.05t$, $1.99\to25.25t$). This is also consistent with
`ultrasonic/FILLING_DIAGNOSTIC_N14_N15.md`, where the selected roots at $n=1.4,1.5$ were all
in-band.

**Physical meaning of "outside":** then $\xi_{{\bf k}s}=\epsilon_{{\bf k}s}-\mu$ never changes
sign, every quasiparticle is gapped, there is no Fermi surface, and the usual
Fermi-surface/DOS-at-$\mu$ picture (which your stage-2 absorption and normal reference $W_N$
use, with $\mu_N$ inside the band) no longer applies. The state is BEC-like, not a
Fermi-surface superconductor. That is why the README currently says out-of-band roots "are not,
by this choice alone, established as stable Fermi-surface superconductors".

### "I don't recall this happening in the Rashba case, probably because the singularity in the DOS means you have to go to extremely low or high densities to see this happen"
The 2D Rashba tight-binding DOS has a van Hove / quasi-1D singularity very close to each band
edge (HHM §II discusses $E_{\rm sad}$ and $E_{\rm min}$; the enhancement paper
[Cappelluti, Grimaldi & Marsiglio, PRL 98, 167002 (2007)](https://doi.org/10.1103/PhysRevLett.98.167002)
is cited as Ref. 16). Where $g(E)$ diverges, $n(\mu)$ is extremely steep: a huge number of states
sits near the edge, so $\mu$ is **pinned** there and a wide range of fillings is accommodated with
$\mu$ still inside the band. Only nearly empty ($n\to0$) or nearly full ($n\to2$) bands — or
strong-coupling gaps comparable to the bandwidth — can push $\mu$ past an edge. HHM's 2018 scans
were mostly at moderate fillings and weaker pairing, so they did not see it. He is explicitly
*not* claiming a theorem that it cannot happen.

Note that your master set has $n=1.885$ (near-full), $\Delta t=4.5t$, $U$ up to $95t$ and gaps of
order $t$: exactly the high-density, strong-coupling corner where the DOS pinning can be
overwhelmed. Your `n=1.885` out-of-band flags are therefore not in conflict with his 2018
experience — they are in the regime he says to look at.

### "in general, the only way to know which solution is correct is to compare the free energies at the fixed filling you're interested in"
This is the operative instruction. The coupled nonlinear equations are **stationarity** conditions
($\delta F=0$), not minimization conditions. `hhm_finite_t.py` already finds a whole list of
residual-verified $T=0$ roots (`candidates`), then selects one by "maximum $D_{\rm eff}$ at $T=0$,
then continuation" — and `solvers.py::find_T0_solution` / `_gap_at_T` do the same "max-gap over
starts" selection. Those are exactly the heuristics he is telling you not to trust. Multiple roots
are generically minima, maxima and saddles of the free-energy functional; even the root with the
highest $T_c$ from the linearized determinant need not be the state that wins below $T_c$.

Three details matter:

* **Fixed filling, i.e. compare $F$, not $\Omega$ at a common $\mu$.** Each root has its own
  $\mu$. Comparing grand potentials at one common $\mu$ compares states at *different* densities.
  Compute $\Omega$ for each root (with its own $\mu$), then $F=\Omega+\mu n$ (per site) and rank
  $F$ at the same $n$ and $T$ — for *each* $(U,\Delta t,V_{SO},n,T)$ point, not once globally.
  In [1902.08316](https://arxiv.org/html/1902.08316v2) Appendix C, Eq. (52) is precisely
  $\partial f/\partial\mu=0$, i.e. the number equation, and $f$ is written with the $+\mu n$ term.
* **Include all constants/double-counting terms.** The decoupling produces a $c$-number term
  (HHM Eq. 28 for $E_g$; 1902 Eq. 15 for $E_{\rm MF}$ and Eq. 22). Omitting it changes the
  ranking, because its size depends on $\Delta$ and differs between roots.
* **Enumerate everything, including the normal state.** Add the trivial $\Delta=0$ solution at
  the same $n$ (with $\mu_N$ from `find_mu_normal`) to the candidate list; a superconducting root
  can be a perfectly good solution of the gap equations and still lie *above* the normal state in
  $F$. Hessian / stability checks (1902 Appendix C) are a useful second filter.

### "You can find more discussion of that in another paper we wrote [1902.08316]"
That paper's whole point is that **several self-consistent gap solutions coexist and the global
free-energy minimum decides**. Its useful pieces for you:

* Appendix B, Eq. (42): the mean-field Helmholtz free-energy density
  $f_{\rm MF}=\frac1N\sum_{\bf k}(\xi_{\bf k}-E_{\bf k}+|\Delta_{\bf k}|^2 g_{\bf k})
  +\frac{2k_BT}{N}\sum_{\bf k}\ln(1-f(E_{\bf k}))+\mu n$, with
  $g_{\bf k}=\frac{1}{2E_{\bf k}}\bigl(1-2f(E_{\bf k})\bigr)$.
  The authors state it outright: *"if we know the solutions to the gap equation, we can simply
  plug them into $f_{\rm MF}$ and compare the resulting free energies"* — i.e. you do not have to
  minimize the full variational functional, just evaluate $F$ on each root you already have.
* Eq. (43)/(48): the variational functional for which the gap equation is $\delta f/\delta\Delta=0$.
* Appendix C: gap solutions are the *critical points* of $f$; $\mu$ is fixed by the number equation;
  multiple $T_c$ eigenvalues and symmetry-changing transitions below $T_c$ occur (Figs. 2–3).
  Hence "which linearized channel has the highest $T_c$" does not settle the low-$T$ phase.
* They also warn that competing phases can have **very small free-energy differences**, so the
  ranking needs strict numerical control (same grid, same quadrature/smoothing, same $\beta$).
* Appendix A footnote: Hartree–Fock terms "renormalize the bandwidth and the chemical potential"
  — the literal source of the word *renormalize* in his email.

---

## 3. What this means for this repository

| Current state of the repo | What Joel's reply implies |
|---|---|
| `MU_WINDOW_POLICY = "relaxed"` retains all residual-verified roots and flags `mu_window.inside=false` (README policy note, `CORRECTION_LOG.md` §4/D1: 521 of 1,515 family records out of band). | Consistent with "possible". But retaining is not deciding: every flagged record needs an $F$ ranking before it can carry a physical claim. Conversely, the old **strict** policy (reject out-of-band) is *not* justified as a principle — it was, as `CORRECTION_LOG.md` says, a conservative presentation choice. |
| `FILLING_DIAGNOSTIC_N14_N15.md`: "This scan does **not** calculate the HHM Helmholtz/free energy, compare competing roots, or identify the thermodynamically stable branch … `stability` is explicitly marked `not assessed`". | His email confirms that this is the missing piece, and that its "next step" paragraph (derive $\Omega$, enumerate all roots, $F=\Omega+\mu N$, compare at fixed $n,T$) is the right recipe. |
| Stage 1 selects roots by max $D_{\rm eff}$ at $T=0$ and continuation (`solvers.py`, `hhm_finite_t.py`); $T_c$ comes from the linearized determinant. | Both are heuristics he explicitly rules out as decision criteria. Branch switches below $T_c$ are possible (1902 Figs. 2–3), so a $W/W_N(T/T_c)$ curve could be built on the wrong branch. |
| Stage 2 computes $W/W_N$ from an energy-space DOS at $\mu$ with a normal reference at $\mu_N$ inside the band. | If the $F$-winning root is out of band, there is no Fermi surface and this construction (and the interpretation of the result) must be revisited. If it loses, those out-of-band $W/W_N$ points are diagnostics only and should not be quoted. |

**Practical checklist (no numbers claimed here):**

1. At each $(U,\Delta t,V_{SO},n,T)$, enumerate **all** self-consistent roots: reuse the
   multi-start grids in `hhm_finite_t.py`, sign-fold consistently (`_fold_and_verify`),
   residual-check, deduplicate, and add the normal-state root.
2. Derive the HHM grand potential from the diagonalized mean-field Hamiltonian, including the
   constant term. HHM Eq. (28) gives $E_g=\frac12\sum_{{\bf k}s}
   [(\epsilon_{{\bf k}s}-\mu)-E_{{\bf k}s}+\bar\Delta_{{\bf k}s}b^*_{{\bf k}s}]$ at $T=0$; the
   finite-$T$ form is 1902 Eq. (40)–(42) with the entropy of free Bogoliubov quasiparticles.
   Fix the prefactors against your solver's $\frac{1}{2N}\sum_{{\bf k}s}$ normalization and
   verify $\partial\Omega/\partial\mu=-n$ numerically before using it — do not copy a prefactor
   blindly.
3. Compute $F_i=\Omega_i+\mu_i n$ (per site) for every root at the **same** $n$ and $T$, using the
   same $N_k$, $\beta$, quadrature and DOS smoothing for all candidates.
4. Select the global minimum (optionally check the Hessian / compare with $\Delta=0$); record
   $\Delta F$ to the runner-up, with an $N_k$/quadrature convergence check.
5. Only then feed the winning $(\Delta^0,\Delta^s,\mu)$ to stage 2. Re-run the master-set and
   family $W/W_N$ numbers from that branch, keep the strict/relaxed historical datasets separate
   as the correction log requires, and state explicitly whether the winner has a Fermi surface.

---

## 4. What the email does **not** say

* It does not say "your out-of-band roots are physical", nor "they are stable", nor "discard
  them". It says the only way to decide is a free-energy comparison at fixed filling.
* It does not say $\mu$ must lie inside the band for a valid superconductor; conversely it does
  not say an out-of-band solution is a normal Fermi-surface BCS state (it is not — it is fully
  gapped).
* It does not validate the specific $T_c$, $\Delta^0$, $\Delta^s$, or $W/W_N$ values of this
  repository; he explicitly lacks the code to check.
* It is not a comment on the coherence-factor/ultrasonic-attenuation part of your work
  (variants (a)–(d), Case I/II, Hebel–Slichter benchmarks) — only on stage-1 branch selection.

## 5. If you write back

Useful, narrow questions: (i) whether their 2018 mean-field $E_g$ (HHM Eq. 28) is exactly the
grand potential they would rank with, or whether Hartree terms from the $\Delta t$ decoupling
should be added for the ranking; (ii) whether they ever compared free energies of competing
roots in the HHM parameter regime (they did in the 2019 extended-Hubbard paper, but with a
different interaction); (iii) whether they would expect a first-order branch switch below $T_c$
at $U\sim95t$, $\Delta t=4.5t$, $n=1.885$.

---

## 6. Update (2026-11-26): the recommendation is implemented; the strict-family figures are modified

The "practical checklist" of §3 is now executed in code, and **the strict-policy family figures
are modified on the basis of the free-energy comparison** (not on band-window flags or residual
norms).

### 6.1 The verified free-energy functional

`project/ultrasonic/fe_ranking_core.py` implements the ranking. Every candidate root solves the
repository's **canonical** residual `gap_equations.make_residual(Delta_t)` at fixed
$(n, T) = (1.885,\ T_{\rm rank})$, so all roots share one filling convention
$n = M[1-(\xi/E)\tanh(\beta E/2)]$. The free energy per site is

$$
\Omega = M\big[\xi - E + 2\bar\Delta b - \tfrac{2}{\beta}\ln(1+e^{-\beta E})\big]
+ U A^{2} - \tfrac{4\Delta_t}{t} A B, \qquad
F = \Omega + \mu n ,
$$

with $b = \bar\Delta\tanh(\beta E/2)/(2E)$, $A = M[b]$, $B = M[\varepsilon b]$. The quasiparticle
part is HHM Eq. (28) at $T=0$ plus the free-quasiparticle term; the interaction constant follows
from the exact vertex identity $\mathrm{term}_s(k) = U - (2\Delta_t/t)\,\varepsilon_s(k)$ of
`kgrid.build_kgrid`, i.e. the separable symmetric pairing kernel
$V(k,k') = U - (2\Delta_t/t)(\varepsilon_k + \varepsilon_{k'})$ with channel matrix
$G = \begin{pmatrix} U & -2\Delta_t/t \\ -2\Delta_t/t & 0\end{pmatrix}$, whose MF decoupling
constant is $2\cdot\frac12 [A,B]\,G\,[A,B]^T$. The gap-term coefficient $2\bar\Delta b$ and the
factor 2 in the constant were fixed by an exact least-squares fit of the gap-stationarity
conditions at three roots: $C = 2.000000$, $\alpha = 2.000000$, residual $7\times10^{-10}$.

**Verification battery** (`fe_verification_battery.json`; run `python fe_ranking_core.py`):

| check | requirement | max error over the ranked roots |
|---|---|---|
| V1 normal-state identity | $\Omega(\bar\Delta{=}0) = 2M[-\ln(1+e^{-\beta\xi})/\beta]$ exactly | $0$ (machine) |
| V2 number equation | $n = n_{\rm target}$ at every root | $1.6\times10^{-14}$ |
| V3 $\mu$-derivative | $-\partial\Omega/\partial\mu = n$ at fixed gaps | $1.3\times10^{-10}$ |
| V4 gap stationarity | $\partial F/\partial D_0 = \partial F/\partial \Delta^s = 0$ at every root | $1.2\times10^{-9}$ |

### 6.2 Correction of the earlier master-set ranking

The first `free_energy_ranking.py` (PR #24) hand-copied the residual with a $1/N_k^2$ k-sum
weight against $2N_k^2$ band states — twice the canonical mean, while its constant term was not
rescaled — so its SC roots solved a *different* filling equation ($n_{\rm calc} = 1+n = 2.885$
instead of $2n = 3.77$) and its $F$ comparison mixed two fillings; its $\Omega$ additionally
carried a 2x kinetic term and an $\ln(1-f)$ entropy form that fails V1. **Those numbers are
void and superseded** by the corrected run (`free_energy_ranking_results.json`, regenerated
2026-11-26):

| root | $D_0$ | $\Delta^s$ | $\mu$ | band | $F$ | verdict |
|---|---|---|---|---|---|---|
| SC | 0.324025 | 1.527106 | 4.417235 | in | **−0.567795** | **winner** |
| normal | 0 | 0 | 4.237364 | in | −0.517614 | runner-up |

At the master set ($U=95t$, $\Delta t=4.5t$, $V_{SO}=0.8t$, $n=1.885$, $T=0.1$) the
self-consistent SC root — the strict policy's kept answer — is the thermodynamic winner
($\Delta F \approx 0.050$ per site); the previous "normal state wins" conclusion was an artifact
of the unequal-filling comparison.

### 6.3 The strict-family figures are now modified (FE verdicts)

`project/ultrasonic/regenerate_strict_family_figures_fe.py` ranks the roots at all 1,520 family
$(U,V_{SO})$ points ($T_{\rm rank}=0.1$) and regenerates the four $W/W_N$ family figures into
`project/ultrasonic/figures/strict_policy_fe/`, with the FE verdicts recorded per point in
`project/ultrasonic/results/strict_policy_fe/strict_family_data_fe.json`
(verification maxima over the whole scan: $|n_{\rm err}| \le 1.6\times10^{-14}$,
$|\mu\text{-check}| \le 1.3\times10^{-10}$, $|\partial F| \le 1.2\times10^{-9}$):

* **526 of 1,520 family points (538 plotted rows)**: the strict policy drops every root there
  (out-of-band $\mu$), but the dropped root **is** the $F$-winner at $T=0.1$ —
  $F_{\rm removed} < F_{\rm normal}$. These are the *removed-yet-physical* answers: their
  $W/W_N$ curves are **restored** in the figures as dashed orange curves with square markers
  (taken from the relaxed archive branch, which the $T=0.1$ winner continues at every one of
  the 538 rows).
* **0 points**: a strict-kept in-band root is metastable at $T=0.1$ (the strict curves that are
  drawn are everywhere the $F$-winner; had any been beaten, they would carry open orange
  squares).
* **153 points**: the comparison is trivial at $T_{\rm rank}=0.1$ (the strict branch has
  $T_c < 0.1$, so no SC root exists at the ranking temperature); flagged
  `fe_trivial_comparison` in the JSON and not marked in the figures.

So the figure modification is exactly the free-energy recommendation in visual form: where the
strict policy shows *nothing*, the thermodynamic answer is drawn back in; where it shows a
curve, that curve has passed the $F$ comparison; nothing is restored or removed on the basis
of the band-window flag alone. The visible discontinuity where a restored ribbon meets a
strict curve (e.g. $U \approx 47t$ at $V_{SO}=0$) is the physical first-order switch between
competing branches — the comparison, not the plotting, decides which side is drawn solid.

### 6.4 Caveats that travel with these figures

* $T_{\rm rank}=0.1$ is a single-temperature verdict (the master-set convention); the curves
  themselves span $T/T_c \in (0,1)$. For points with $T_c < 0.1$ the comparison is trivial and
  flagged as such; a temperature-resolved $F(T)$ ranking along each branch is the natural next
  refinement.
* The enumeration is multi-start on the canonical residual (branch seeds + generic seeds); it
  finds all roots we know how to find, but "all roots" is a numerical claim, not a proof.
* $W/W_N$ on an out-of-band root describes a state with no Fermi surface; restoring the curve
  answers "which state is thermodynamic", not "does the ultrasonic construction remain valid
  there" — §3's last row still applies to the interpretation of the restored curves.

## References

* [arXiv:1801.08988](https://arxiv.org/abs/1801.08988) — full text: [HTML v2](https://arxiv.org/html/1801.08988v2)
  (Eqs. 15, 20, 27–28, 32–38; §II DOS discussion; §V density dependence).
* [arXiv:1902.08316](https://arxiv.org/abs/1902.08316) — full text: [HTML v2](https://arxiv.org/html/1902.08316v2)
  (§II "the answer is whatever minimizes the free energy density"; Appendix A Eqs. 13–15, 22;
  Appendix B Eqs. 40–48; Appendix C Eqs. 51–53 and critical-point discussion).
* In-repo: `CORRECTION_LOG.md` §4 (D1), `README.md` policy notice,
  `project/ultrasonic/FILLING_DIAGNOSTIC_N14_N15.md`, `project/sc_params/gap_equations.py`,
  `project/sc_params/solvers.py`, `project/sc_params/hhm_finite_t.py`,
  `project/sc_params/parameters_tc.py`.
