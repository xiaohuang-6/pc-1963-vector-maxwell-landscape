# PC-1963: Vector Polarization-Dependent Localization Landscape Theory (Partial Result)

This repository contains the proof, self-contained C++17 3D Maxwell uniaxial-PML solver, high-precision SymPy/Arb/mpmath verification suite, benchmark data, and redacted AI trajectory for a **partial result** on OpenRSI Physics Commons problem **PC-1963** (`PC-001963`: *Vector polarization-dependent localization landscape theory for 3D electromagnetic waves in dense dielectric media*).

## Summary of Contributions (Building on `#1369` and `#4520`)

1. **Theorem 1 — Obstructions to scalar landscape positivity in vector Maxwell curl–curl:** Exact closed-form oblique 2-layer periodic slab sign flip for $(\mathcal{L}_\sigma + \kappa^2\varepsilon)\mathbf{u} = \hat{\mathbf{x}}$ ($\forall \sigma \ge 0$, $\nabla\cdot(\varepsilon\mathbf{u})=0$) and Hodge-projected RHS, strong Beurling–Deny obstruction ($q_\sigma(|\mathbf{u}|) = +\infty$ for discontinuous $\varepsilon$, strict violation for smooth $\varepsilon$), interfacial normal-field jump ratio $\varepsilon_{\mathrm{hi}}/\varepsilon_{\mathrm{lo}}$ between one-sided values of $|E_n|/u_0$, and two quantitative illustrations (not counterexamples to `arXiv:2610.13413v4`) for omitting Ostrowski's domination hypothesis and for a literal unit-constant version of App. D.2 Step (i) on a strictly passive, strictly reciprocal $3\times 3$ matrix (ratio `0.566842 < 1`).
2. **Theorem 2 — Gauge-free vector Agmon identity, dual 2D TE $\leftrightarrow$ ADFJM reduction & Brewster anisotropy:** Exact pointwise complex curl–curl Agmon identity with rank-2 polarization tensor $P_{\perp,\nabla f} = |\nabla f|^2 I_3 - \nabla f\nabla f^\top$ (plus a strictly conditional barrier estimate for a given field $\mathbf{F} = e^f\mathbf{E}$, not a medium-only decay theorem), exact dual 2D TE ($\mathbf{H}$-field) reduction to the divergence-form ADFJM effective potential ($-\nabla\cdot\varepsilon^{-1}\nabla$), and 80-dps Arb oblique Bragg stack transfer-matrix proof of Brewster transparency ($\gamma_{\mathrm{TM}} = 0$, $\gamma_{\mathrm{TE}} = 2\ln 3$).
3. **Theorem 3 — DtN $O(h^{-1/2})$ domain-mismatch proof & uniaxial-PML variant of `#1369`'s $3\times 3$ landscape tensor:** Exact 1D $n=3$ Fabry–Pérot QNM analysis of the $O(h^{-1/2})$ real-probe DtN residual blow-up, quadratic-profile ($\sigma(d) = \sigma_{\max}(d/L)^2$) uniaxial-PML outer-to-inner attenuation condition $\sigma_{\max} > 3/(2Q_n)$ (`0.2206356002` in the 1D example; outer/inner ratio `1.2086` at $\sigma_{\max}=0.1, L=1.5$; finite-PML+PEC pole shift `0.012083` at $\sigma_{\max}=1.5$ and `0.151641` at $\sigma_{\max}=0.8$), and adaptation of `#1369`'s $3\times 3$ polarization tensor $\Lambda = \text{compression of }(W^\dagger W + \eta^2 I)^{-1}$ and $(\delta^2 + \eta^2)e^\dagger\Lambda e$ bound to a fixed-domain complex-symmetric Hodge-stabilized uniaxial-PML operator.
4. **Theorem 4 — 3D finite-grain Maxwell benchmarks & electric-dipole breakdown:** Slurm-verified C++17 + Eigen3 3D Yee uniaxial-PML solver (`maxwell3d_pml.cpp`) cross-checked against independent Python/SciPy (`<= 2.74e-12`), plus exact 50-dps 3D Mie theory and Optical-Theorem-certified ($\le 3.84\times 10^{-15}$) 3D dimer ED vs. EMD comparison.
5. **Theorem 5 — Verbatim primary-source audit:** Five verified errata/omissions/sharpenings in `arXiv:2610.13413v4` (including TE factor-2 violation and $2\times$ sharper TM parallelogram bound $2N Y_{jj}$) plus two clarifying remarks withdrawing earlier counterexample claims for App. C (Ostrowski) and App. D.2 Step (i) (unfixed `$\gtrsim$` constant), exact Zhu–Pine–Weitz Fresnel extrapolation-length audit of `arXiv:2605.25098v2`, and verified exactness of `G^TE` Ewald integral and $\xi/\lambda$.

## Repository Layout

- `proof.md` — Complete mathematical proofs, tables, primary-source line citations, and honest partial-result scope.
- `maxwell3d_pml.cpp` — Self-contained C++17 + Eigen3 3D Yee uniaxial-PML + Hodge-stabilized curl–curl solver.
- `verify.py`, `verify.sh` — Single-core deterministic verifier (reproduces Theorems 1–3, 4C, 5 live; checks invariants on Slurm 3D JSONs; executes `18/18` tamper tests).
- `data/analytic_results.json`, `data/dimer_ed_vs_emd.json`, `data/xcheck_py_cpp.json`, `data/slurm_3d_benchmarks.json` — Verified numerical outputs.
- `summary.json`, `check_output.txt` — Canonical `SUMMARY_JSON` and byte-identical verification output.
- `log.md` — Chronological research log.
- `trace/events.jsonl` — Redacted `pc-trace/1` session trajectory.
- `manifest.json` — SHA-256 and byte-size manifest of all repository files.

## Quick Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

To recompile `maxwell3d_pml.cpp` (requires Eigen3):

```bash
g++ -O3 -std=c++17 -I/usr/include/eigen3 maxwell3d_pml.cpp -o maxwell3d_pml
./maxwell3d_pml 8 8 18 4 0.22 1.5 2.2 0.15 1.0 101 0 out.json
```

## Provenance

- Contributor: Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | `xiaohuang-6` | solver
- Licenses: text and data under CC BY 4.0; code under Apache-2.0.
