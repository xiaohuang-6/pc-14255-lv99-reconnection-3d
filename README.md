# PC-014255: Audited 3D Resistive-MHD Baseline, Solver Fixes, and Revision-1 Diagnostics

Partial, machine-verified **baseline-audit and solver-repair** contribution to Physics Commons problem **`PC-014255`** (*Testing a field-line-wandering reconnection rate at zero guide field*).

> **Status: Partial / Negative-Diagnostic Audit (Open Question Remains Open; Revision-1).**
> This repository does **not** reproduce or resolve the $\sim 0.03\,V_A$ self-generated 3D turbulent reconnection state of Ming & Russell (2026, arXiv:2611.09354). It audits the 3D compressible resistive-MHD solver and 11 completed production shards, fixes concrete solver and diagnostic bugs, segregates legacy unpatched runs, and documents quantitatively why the existing runs remain **quasi-2.5D and non-turbulent** — without claiming a valid X-line reconnection rate from archived box-flux derivatives or an intrinsic field-line-divergence power law.

## Key Revision-1 Corrections (Addressing All Review Points)

1. **Box-contained $|B_y|$ flux derivatives vs. X-line reconnection rate:**
   - The archived quantities previously labeled `vrec_ss`, `vrec_rise`, and `vrec_end3` are **$d\Psi_{\mathrm{box}}/dt$**, the time derivative of the $|B_y|$ flux *still inside the box*. With open $x$-boundaries, $d\Phi_y^+/dt = [-E_z^{\mathrm{eff}}(0,0)] - [-E_z^{\mathrm{eff}}(+L_x/2, 0)]$ equals the X-line rate minus the flux carried out through the open $x$-boundaries (and $|B_y|$ folds sign reversals). All comparisons of `dpsi_box_dt` against $\sim 0.03\,V_A$ and against $\Delta y_{\mathrm{rms}}(L/2)/L$ (`implied_C_LV_ratio`) are **removed**.
   - The 11 archived shards did **not** save upstream $\Phi_x(x=0, t)$ or $E_z(0,0)$, so their X-line reconnection rates cannot be recovered.
   - New targeted reruns (`data/recheck_diagnostics.json.gz`, `diag_recheck.cpp.gz`) measure upstream $B_x$ flux loss `-dPhi_x0/dt` at $x=0$ (which includes resistive and numerical dissipation) alongside explicit X-line `-E_z(0,0)`, resistive `-eta J_z(0,0)`, open-$x$ `-E_z(+L_x/2,0)`, and wall residual `E_z(0,+L_y/2)`. For $t \ge 4.8$ (`SL=1e4, Pm=1, seed=42`, `solve_fixed_v2.cpp`):
     - `48×36×24`: `-dPhi_x0/dt = +0.01953`, `-E_z(0,0) = +0.00174` (resistive `+0.00062`), `E_z(+L_y/2) = -8.35e-4`, inferred numerical dissipation `~+0.01863`, `-E_z(+L_x/2,0) = +0.00850`, while `dPsi_box/dt = +0.00028`.
     - `96×72×8`: `-dPhi_x0/dt = +0.01090`, `-E_z(0,0) = +0.00148` (resistive `+0.00105`), `E_z(+L_y/2) = -8.06e-5`, inferred numerical dissipation `~+0.00951`, `-E_z(+L_x/2,0) = +0.00440`, while `dPsi_box/dt = -0.00049` (with $B_y$ reversing sign across $x>0$: `by_pos_frac_xp = 0.54`).
     - Halving the grid spacing cuts the inferred numerical dissipation nearly in half (`~0.0186 → ~0.0095`), consistent with 1st-order minmod/Rusanov numerical diffusion across the Harris sheet.

2. **Withdrawal of intrinsic `alpha_exc ≈ 1` linear/ballistic divergence claim:**
   - The previous claim that all runs show intrinsic linear/ballistic field-line divergence with $\alpha_{\mathrm{exc}} \approx 1$ is **withdrawn**.
   - The archived `solve_fixed_v2.cpp` controls in `data/local_checks.json.gz` (`48×36×24`, $d_{\mathrm{init}} = 0.5\Delta y$) yield **`alpha_exc = 1.2716–1.2755`** (omitted in the original text).
   - Multi-separation sweeps (`d_init / dy` from `0.005` to `1.0–2.0`, including five separations well below `0.5 dy`, on the identical final snapshot and seed set) show both $\alpha_{\mathrm{exc}}$ and $\Delta y_{\mathrm{exc}}(L/2)$ depend strongly on $d_{\mathrm{init}}$:
     - `v2 48×36×24`: $\alpha_{\mathrm{exc}} \in [1.137, 2.216]$ (`[0.377, 2.198]` on common survivors), $\Delta y_{\mathrm{exc}}(L/2) \in [0.00813, 0.03626]$.
     - `fixed 48×36×24`: $\alpha_{\mathrm{exc}} \in [0.421, 1.502]$, $\Delta y_{\mathrm{exc}}(L/2) \in [0.00037, 0.03409]$.
     - `orig 48×36×24`: $\alpha_{\mathrm{exc}} \in [0.059, 1.494]$, $\Delta y_{\mathrm{exc}}(L/2) \in [0.00010, 0.05115]$.
     - `v2 96×72×8`: $\alpha_{\mathrm{exc}} \in [0.748, 1.632]$ (`[0.934, 2.346]` on common survivors), $\Delta y_{\mathrm{exc}}(L/2) \in [0.00152, 0.00802]$.
   - Even on the 11 archived shards ($d_{\mathrm{init}} = 0.5\Delta y$), $\alpha_{\mathrm{exc}}$ shifts with fit window (`0.517–0.734` on `[0.05, 0.2]`, `0.822–0.985` on `[0.2, 0.8]`, `0.900–1.095` on `[0.5, 1.0]`).
   - **Separation-independent findings only:** `dz_rms(L/2)` stays tiny across all tested separations ($\le 1.69\times 10^{-5}$ in reruns; $\le 9.05\times 10^{-5}$ in archived shards), `by_zfluc_rms` at $y=0$ stays tiny ($< 5\times 10^{-5}$ at `48×36×24`; $8.22\times 10^{-13}$ at `96×72×8`), and `psi_end` / `e_mag_end` vary by $\le 0.051\%$ across initial velocity noise $\in \{0, 0.005, 0.05\}$.

3. **Corrected Dedner GLM damping bug explanation & control specificity:**
   - The previous characterization of `solve.cpp`'s GLM bug as **explicit stiffness is withdrawn**. `solve.cpp` sets `cp2_inv = 1 / (0.18 * hmin * 1.0)`, giving damping rate $c_h^2/(0.18 h_{\min})$ instead of the intended $c_h/(0.18 h_{\min})$. Across all verified controls (`48×36×24`, `48×36×16`, `48×36×8`, `96×72×8`), $s_{\max} \le 1.72$ so **$c_h = 0.5 s_{\max} \le 0.86 < 1$**. Thus the original damping rate is **smaller (weaker)** than intended by a factor of $c_h$, and $\Delta t \cdot c_h^2/(0.18 h_{\min}) \le 0.676$ on `48×36×24` (`0.716` on `96×72×8`) — well within the SSP-RK2 real-axis explicit stability limit (`2.0`) and smaller than the intended `0.8333` at `cfl = 0.30`.
   - The `8.61×` (`0.17811 → 0.02070`, `diag=0.40`) / `9.70×` (`0.17811 → 0.01837`, `diag=0.20`) `divb_max` reduction is **specific to the `48×36×24`, `cfl=0.30` control** (where `dz = dx = hmin` and `solve.cpp` develops transient `|psi_GLM|` growth to `1.056` and `divb_max = 0.19294` at `diag=0.25`). By contrast:
     - `48×36×8` (`cfl=0.30`): `solve.cpp` gives **`0.01681`**, `solve_fixed.cpp` gives **`0.02067`** (higher than `solve.cpp`), and `solve_fixed_v2.cpp` gives **`0.01799`**.
     - `48×36×16` (`cfl=0.30`): `solve.cpp` gives **`0.01693`**.
     - `48×36×24` (`cfl=0.15`): `solve.cpp` gives **`0.01702`**.
   - Additionally, `solve_fixed.cpp` applies `exp(-dt * ch / (0.18 * hmin))` twice per step (once after each SSP-RK2 stage, i.e., $2\times$ damping per step), whereas `solve_fixed_v2.cpp` applies `exp(-0.5 * dt * ch / (0.18 * hmin))` symmetrically before and after SSP-RK2.

## Other Audited Findings

- **Ohm's-law resistive sign bug (Medium):** Both `solve.cpp` and `solve_fixed.cpp` compute `ez_res = -eta * <J_z>` instead of `+eta * <J_z>`. Fixed in `solve_fixed_v2.cpp` along with symmetric midplane averaging over $j = n_y/2 - 1, n_y/2$.
- **Audited production shards (11 completed, `tmax = 8.0`, `n_pairs = 4096`):**
  - **Primary patched-solver (`solve_fixed.cpp`, 7 shards):** `tasks 0–2` (`256×192×128`, $S_L = 10^5$, $\mathrm{Pm}=1$) and `tasks 12–15` (`192×144×96`, $S_L = 10^4$, $\mathrm{Pm}\in\{1,2\}$).
  - **Segregated legacy-unpatched (`solve.cpp`, 4 shards, `data/legacy_unpatched/results_4..7.json.gz`):** `tasks 4–7` (`320×224×128`, $S_L = 10^5$, $\mathrm{Pm}\in\{1,2\}$).
  - Across all 11 shards: `dz_rms(L/2) <= 9.05e-5`, `E_mag(8)/E_mag(0) = 0.379–0.424`, `delta_stoch/delta_inner = 0.819–0.931 < 1` (opposite of Beg et al. 2022's ~6× because $(x,z)$-plane-mean subtraction conflates coherent 2D X-point structure with turbulence).

## Reproduction

Pure Python 3 standard library only (zero external dependencies):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

- Verified byte-identical across two consecutive runs with **18 manifest artifacts (184,648 bytes)** and **15/15 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `ea0d30f10f893a0c9b1245761f62ab956d25fb461f3510d47b8b4ce063c60701`

## Repository Contents

- `proof.md` — governing equations, bug audit (B1–B9), full shard tables (box $|B_y|$ flux derivatives clearly labeled), revision-1 flux-budget / multi-separation / GLM-stability analyses, literature context, and scope limits
- `verify.py` / `verify.sh` — pure-stdlib verifier + 15/15 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable revision-1 audit summary
- `manifest.json` — top-level SHA-256 manifest of repository files
- `log.md` — verification, bug-audit, and revision-1 update log
- `data/` — losslessly compressed (`gzip -9 -n`) problem metadata, solver versions (`solve.cpp.gz`, `solve_fixed.cpp.gz`, `solve_fixed_v2.cpp.gz`), revision-1 diagnostic driver (`diag_recheck.cpp.gz`), 7 primary shards, segregated `legacy_unpatched/` (4 shards), `local_checks.json.gz`, `recheck_diagnostics.json.gz`, and `data/manifest.json`
