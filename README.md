# PC-014255: Audited 3D Resistive-MHD Reconnection, Solver Fixes, and Field-Line-Dispersion Analysis

Partial, machine-verified **baseline-audit and solver-repair** contribution to Physics Commons problem **`PC-014255`** (*Testing a field-line-wandering reconnection rate at zero guide field*).

> **Status: Partial / Negative-Diagnostic Audit (Open Question Remains Open).**
> This repository does **not** reproduce or resolve the $\sim 0.03\,V_A$ self-generated 3D turbulent reconnection state of Ming & Russell (2026, arXiv:2611.09354). Instead, it audits the 3D compressible resistive-MHD solver and 11 completed production shards, fixes two concrete solver/diagnostic bugs, segregates legacy unpatched runs, and demonstrates quantitatively why the existing runs remain in a **quasi-2.5D, non-steady, open-boundary-decaying regime** with **linear/ballistic** ($\alpha_{\mathrm{exc}} \approx 0.82\text{--}0.99$) rather than Richardson superdiffusive ($\alpha = 1.5$) field-line separation.

## Key Verified Findings

1. **Bug audit & solver patches (`solve.cpp` → `solve_fixed.cpp` → `solve_fixed_v2.cpp`):**
   - **Dedner GLM damping bug (HIGH):** Original `solve.cpp` sets `cp2_inv = 1 / (0.18 * hmin * 1.0)` inside explicit SSP-RK2, scaling damping as $c_h^2/(0.18 h_{\min})$ instead of $c_h/(0.18 h_{\min})$. Operator-split exponential decay (`solve_fixed.cpp`) reduces $\max |\nabla\cdot\mathbf{B}|\Delta x/B_0$ by **8.61×** on the verified `48×36×24` control (`0.1781 → 0.0207`) and eliminates crashes in `sample_B` via finiteness guards. Symmetric Strang splitting (`solve_fixed_v2.cpp`) reduces $\max |\nabla\cdot\mathbf{B}|\Delta x/B_0$ by **9.70×** (`0.1781 → 0.0184`, `11.3%` below `solve_fixed.cpp`).
   - **Ohm's-law resistive sign bug (MEDIUM):** Both `solve.cpp` and `solve_fixed.cpp` compute `ez_res = -eta * <J_z>` instead of `ez_res = +eta * <J_z>` (inconsistent with $\mathbf{E} = -\mathbf{v}\times\mathbf{B} + \eta\mathbf{J}$). Fixed in `solve_fixed_v2.cpp` alongside symmetric midplane averaging over $j = n_y/2 - 1, n_y/2$.
   - **Additional diagnostics added in `solve_fixed_v2.cpp`:** Initial pair offset $d_{\mathrm{init}} = 0.5\Delta y$, excess dispersion $\Delta y_{\mathrm{rms,exc}}(s) = \sqrt{\max(0, \Delta y_{\mathrm{rms}}^2 - d_{\mathrm{init}}^2)}$, Richardson slope $\alpha_{\mathrm{exc}}$, surviving pair count $n_{\mathrm{surv}}(s)$, upstream $|B_x|$, and true 3D $z$-fluctuation RMS of $B_y$ at $y=0$.

2. **Primary patched-solver dataset (7 shards, `solve_fixed.cpp`, `n_pairs = 4096`, `t_max = 8.0`):**
   - `tasks 0–2` (`256×192×128`, $S_L = 10^5$, $\mathrm{Pm} = 1$): $\max|\nabla\cdot\mathbf{B}|\Delta x/B_0 = 0.01105\text{--}0.01107$, $v_{\mathrm{rec,ss}} = +0.00425\text{--}+0.00426$ (mixed decay/rebound window $t \ge 4.8$), rising-phase net rate $+0.00586$, late 3-sample rate $+0.00900$, $\alpha_{\mathrm{raw}} = 0.709\text{--}0.754 \to \alpha_{\mathrm{exc}} = 0.918\text{--}0.973$ ($R^2 \ge 0.9915$), $v_{\mathrm{rec,LV,exc}} = 0.01142\text{--}0.01186$, $\Delta z_{\mathrm{rms}}(L/2) \le 9.05\times 10^{-5}$, $E_{\mathrm{mag}}(8)/E_{\mathrm{mag}}(0) = 0.410$, $\delta_{\mathrm{stoch}}/\delta_{\mathrm{inner}} = 0.870$.
   - `tasks 12–15` (`192×144×96`, $S_L = 10^4$, $\mathrm{Pm} \in \{1, 2\}$): $\max|\nabla\cdot\mathbf{B}|\Delta x/B_0 = 0.01155\text{--}0.01157$, $v_{\mathrm{rec,ss}} = +0.00301\text{--}+0.00316$, late 3-sample rate $+0.00449\text{--}+0.00453$, $\alpha_{\mathrm{raw}} = 0.675\text{--}0.685 \to \alpha_{\mathrm{exc}} = 0.943\text{--}0.985$ ($R^2 \ge 0.9893$), $v_{\mathrm{rec,LV,exc}} = 0.01203\text{--}0.01284$, $\Delta z_{\mathrm{rms}}(L/2) \le 6.77\times 10^{-5}$, $E_{\mathrm{mag}}(8)/E_{\mathrm{mag}}(0) = 0.379\text{--}0.386$, $\delta_{\mathrm{stoch}}/\delta_{\mathrm{inner}} = 0.819\text{--}0.825$.

3. **Segregated legacy-unpatched shards (4 shards, `data/legacy_unpatched/results_4..7.json.gz`):**
   - `tasks 4–7` (`320×224×128`, $S_L = 10^5$, $\mathrm{Pm} \in \{1, 2\}$) ran with **unpatched `solve.cpp`** (not mixed into primary dataset): $\max|\nabla\cdot\mathbf{B}|\Delta x/B_0 = 0.00973\text{--}0.00974$, $v_{\mathrm{rec,ss}} = -0.00038\text{--}-0.00026$ (dominated by decaying initial GEM perturbation through $t = 6.6\text{--}6.8$), rising-phase net rate $+0.00169\text{--}+0.00176$, late 3-sample rate $+0.00227\text{--}+0.00252$, $\alpha_{\mathrm{raw}} = 0.298\text{--}0.332 \to \alpha_{\mathrm{exc}} = 0.822\text{--}0.907$ ($R^2 \ge 0.9781$), $v_{\mathrm{rec,LV,exc}} = 0.00365\text{--}0.00395$, $E_{\mathrm{mag}}(8)/E_{\mathrm{mag}}(0) = 0.424$.

4. **Controlled proof that 3D turbulence does not develop (`data/local_checks.json.gz`):**
   - On `48×36×24` (`SL=1e4, Pm=1, tmax=8.0, n_pairs=512`), varying initial velocity noise across `0`, `0.005`, and `0.05` changes `psi_end` by `≤ 0.051%` and `e_mag_end` by `< 0.02%`, while `by_zfluc_rms_end < 5e-5`.
   - Time-step halving (`cfl = 0.15` vs `0.30`) changes `psi_end` by `0.51%`.
   - Open zero-gradient $x$-boundaries plus numerical diffusion drop upstream $|B_x|$ from `1.0000` to `0.3077` (69% loss), and only `208/512` (`40.6%`) field-line pairs survive to $s = L/2$.

5. **Comparison to literature:**
   - **Ming & Russell (2026, arXiv:2611.09354):** antiparallel self-generated turbulent rate $\sim 0.03\,V_A$ (vs. $\sim 0.01\,V_A$ with guide field). Our runs reach only $0.003\text{--}0.009\,V_A$ without 3D turbulence.
   - **Beg, Russell & Hornig (2022, arXiv:2209.04492):** outer stochastic thickness exceeds inner turbulent-EMF scale by $\sim 6\times$. Our runs yield $\delta_{\mathrm{stoch}}/\delta_{\mathrm{inner}} = 0.82\text{--}0.87 < 1$ because coherent 2D inflow/outflow dominates both plane-mean-subtracted profiles.
   - **Beresnyak (2017, arXiv:1301.7424):** spontaneous 3D rate $\sim 0.015\,v_A$ and LV estimate $0.018\,C_{\mathrm{LV}}^3 v_{Ay}$ ($C_{\mathrm{LV}} = 0.94$).
   - **Lazarian & Vishniac (1999, astro-ph/9811037), Kowal et al. (2009, arXiv:0903.2052), Eyink et al. (2013, *Nature* 497, 466):** turbulent fast reconnection requires sustained 3D stochasticity and Richardson superdiffusion ($\Delta_{\mathrm{rms}} \propto s^{3/2}$, $\alpha = 1.5$), not observed here ($\alpha_{\mathrm{exc}} \approx 0.82\text{--}0.99$).

## Reproduction

Pure Python 3 standard library only (zero external dependencies):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

- Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `e2cd9a786ec173c70e99ab6508721753ee1b988920ff84811f4fedae0073b275`

## Repository Contents

- `proof.md` — governing equations, line-by-line bug audit (B1–B9), full shard tables, excess-dispersion proof, local differential tests, verified literature comparison, and explicit scope limits
- `verify.py` / `verify.sh` — pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable audit summary
- `manifest.json` — top-level SHA-256 manifest of repository files
- `log.md` — concise verification and patch audit log
- `data/` — losslessly compressed (`gzip -9 -n`) problem metadata, solver versions (`solve.cpp.gz`, `solve_fixed.cpp.gz`, `solve_fixed_v2.cpp.gz`), 7 primary shards, segregated `legacy_unpatched/` (4 shards), `local_checks.json.gz`, and `data/manifest.json`
