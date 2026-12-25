# Verification and Audit Log (`PC-014255`)

1. Checked GitHub issue registry for `OpenRSI-Foundation/physics-commons` (`PC-14255`): zero existing submissions.
2. Retrieved exact `PC-014255` problem statement (`problem.json`, `selected_500.json`) and verified all literature references via web lookup (Ming & Russell 2026 `arXiv:2611.09354`, Beg, Russell & Hornig 2022 `arXiv:2209.04492`, Beresnyak 2017 `arXiv:1301.7424`, Lazarian & Vishniac 1999 `astro-ph/9811037`, Kowal et al. 2009 `arXiv:0903.2052`, Eyink et al. 2013 *Nature* 497, 466–469).
3. Audited `solve.cpp` and `solve_fixed.cpp` line by line:
   - Confirmed conservative MHD fluxes, induction signs, fast magnetosonic speed, and divergence-free initial GEM-like magnetic perturbation.
   - Confirmed **B1** (Dedner GLM `cp2_inv` scaling bug + explicit stiffness in `solve.cpp`; fixed via operator-split exponential decay + `sample_B` finiteness guard in `solve_fixed.cpp`).
   - Found **B2** (Ohm's-law resistive sign bug `ez_res = -eta * <J_z>` instead of `+eta * <J_z>` in both `solve.cpp` and `solve_fixed.cpp`).
   - Found **B3** (momentum Laplacian viscosity approximation), **B4** (`y = +0.5 dy` midplane offset for `ez_*`), **B5** (unsubtracted `d_init = 0.5 dy` and pair survivorship bias in `measure_lv99`), **B6** (large initial GEM perturbation `psi(0) = 0.10`, mixed decay/rebound window `t >= 4.8`, 58–62% `e_mag` loss), **B7** (`(x,z)`-plane-mean subtraction conflating coherent 2D X-point structure with turbulence), **B8** (sub-grid `delta_SP` at `S_L = 10^5` and non-turbulent quasi-2.5D state), and **B9** (1st-order GLM splitting in `solve_fixed.cpp`).
4. Authored `solve_fixed_v2.cpp` fixing **B1/B9** (symmetric Strang GLM splitting), **B2** (`+eta <J_z>`), **B4** (midplane averaging), and adding `d_init`, `dy_rms_excess`, `alpha_excess`, `n_surv`, `bx_up_mean`, and `by_zfluc_rms`. Compiled cleanly with `-Wall -Wextra` (zero warnings).
5. Executed 6 matched local differential runs at `48×36×24` (`SL=1e4, Pm=1, tmax=8.0, n_pairs=512, seed=42`, archived in `data/local_checks.json.gz`), verifying `8.61×` (`fixed`) and `9.70×` (`v2`) `divb_max` reductions vs `solve.cpp`, Ohm's-law sign restoration, `0.0504%` `psi_end` difference between `noise = 0` and `0.05`, `0.51%` CFL-halving stability, `69.2%` upstream `Bx` drop, and `40.6%` LV99 pair survival at `s = L/2`. Auxiliary `64×48×32` checks (`orig` vs `fixed`, `noise ∈ {0, 0.005, 0.05}`, `cfl=0.15`) independently confirmed the same behavior.
6. Audited all 11 completed production shards:
   - Segregated 7 patched-solver shards (`tasks 0, 1, 2, 12, 13, 14, 15`) as primary dataset.
   - Segregated 4 unpatched `solve.cpp` shards (`tasks 4, 5, 6, 7`) under `data/legacy_unpatched/`.
   - Excluded incomplete `smoke_fix_12.json` (`tmax=0.45, n_pairs=128`); noted missing/segfaulted task IDs.
   - Verified quadrature removal of `d_init` collapses all 11 shards to linear/ballistic divergence `alpha_exc ∈ [0.822, 0.985]` (`R^2 >= 0.9781`), not Richardson superdiffusion (`alpha = 1.5`).
7. Built pure-stdlib `verify.py` + `verify.sh` with 12/12 fail-closed tamper tests, ran twice for byte-identical `check_output.txt`, generated `summary.json` and manifests, and verified zero leak hits across all tracked files and decompressed `.gz` artifacts.
