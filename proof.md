# PC-014255 Audit, Solver Repairs, and Field-Line-Dispersion Analysis

## 1. Problem Statement (`PC-014255`)

In 3D resistive MHD at Lundquist number $S_L = L V_A / \eta = 10^5$ with zero guide field ($B_g = 0$) and self-generated turbulence (no imposed external forcing), two initially antiparallel flux tubes reconnect at a quasi-steady flux-transfer rate of roughly $0.03\,V_A$ (Ming & Russell 2026, arXiv:2611.09354). The open question asks whether the Lazarian–Vishniac (LV99) field-line-wandering mechanism accounts quantitatively for both the effective exhaust width and this independently measured flux-transfer rate in the antiparallel configuration, while distinguishing the inner turbulent-EMF thickness from the outer stochastic layer thickness (Beg, Russell & Hornig 2022, arXiv:2209.04492).

**Scope of this submission:** This is a **partial baseline-audit and solver-repair contribution**. It verifies 11 completed 3D resistive-MHD shards (7 primary patched-solver runs + 4 segregated legacy-unpatched runs), identifies and fixes concrete solver and diagnostic bugs, provides a controlled local differential suite, and documents quantitatively why the current runs do **not** enter the self-generated 3D turbulent reconnection regime of `PC-014255`. The open question remains **open**.

---

## 2. Governing System and Discretization (`solve.cpp` / `solve_fixed.cpp` / `solve_fixed_v2.cpp`)

The code evolves the 8-variable isothermal compressible resistive–viscous MHD system with Dedner hyperbolic–parabolic GLM divergence cleaning on $(x, y, z) \in [-L_x/2, L_x/2] \times [-L_y/2, L_y/2] \times [0, L_z]$ with $(L_x, L_y, L_z) = (1.0, 1.0, 0.5)$:

$$\mathbf{U} = (\rho, \rho v_x, \rho v_y, \rho v_z, B_x, B_y, B_z, \psi_{\mathrm{GLM}})^\top, \qquad p_T = c_s^2 \rho + \tfrac{1}{2}|\mathbf{B}|^2,$$

with $c_s = 1.0$, $B_0 = 1.0$, $\rho_0 = 1.0$ ($V_A = 1.0$, plasma $\beta = 2 c_s^2 / V_A^2 = 2$), $\eta = L_x V_A / S_L$, $\nu = \mathrm{Pm}\,\eta$.

- **Flux verification:** `phys_flux` matches conservative isothermal MHD in Heaviside–Lorentz units ($\mu_0 = 1$), with induction flux $F_d(B_k) = v_d B_k - v_k B_d$ satisfying $\partial_t \mathbf{B} = \nabla \times (\mathbf{v}\times\mathbf{B}) - \nabla\psi_{\mathrm{GLM}}$, and $\partial_t \psi_{\mathrm{GLM}} + c_h^2 \nabla\cdot\mathbf{B} = -(c_h^2 / c_p^2)\psi_{\mathrm{GLM}}$.
- **Fast magnetosonic wave speed:** $c_f = \sqrt{\frac{1}{2}\!\left[(c_s^2 + B^2/\rho) + \sqrt{(c_s^2 + B^2/\rho)^2 - 4 c_s^2 B_n^2/\rho}\right]}$ with local Lax–Friedrichs (Rusanov) dissipation $s_{\max} = \max(s_L, s_R, c_h)$ and $c_h = 0.5 \max_{\Omega} s$.
- **Boundary conditions:** periodic in $z$; conducting free-slip impermeable walls in $y$ ($v_y, B_y, \psi_{\mathrm{GLM}}$ odd; $\rho, v_x, v_z, B_x, B_z$ even); zero-gradient outflow in $x$.
- **Initial condition:** pressure-balanced Harris sheet $B_{x0} = B_0 \tanh(y/\delta_0)$, $\rho = \rho_0 + \frac{1}{2} B_0^2 \mathrm{sech}^2(y/\delta_0)/c_s^2$ ($\delta_0 = 0.04 L_x$), plus a large GEM-like perturbation (`pert_gem = 0.05`, giving $|B_{y,\max}| = 2\pi \cdot 0.05 B_0 \approx 0.314 B_0$ and $\Psi(0) = 0.10$) modulated by $1 + 0.1 \cos(2\pi z/L_z)$, plus localized uniform velocity noise of amplitude `pert_noise = 0.005`.
  - Divergence check on initial magnetic perturbation: $\partial_x(\delta B_x) + \partial_y(\delta B_y) = 2\pi^2 (\mathrm{pert\_gem}) B_0 (L_x L_y)^{-1} \sin(2\pi x/L_x)\sin(\pi y/L_y) \cdot (1 - 1) = 0$, and $\delta B_z = 0$, so the $z$-modulation preserves $\nabla\cdot\delta\mathbf{B} = 0$ exactly.

---

## 3. Line-by-Line Code Audit and Bug Fixes

| ID | Location | Severity | Defect | Status |
|---|---|---|---|---|
| **B1** | `solve.cpp:330, 879` | **High** | `cp2_inv = 1/(0.18 * hmin * 1.0)` yields `psi_damp = ch^2 / (0.18 * hmin)` (wrong scaling in $c_h$, explicit stiffness in SSP-RK2). Legacy production tasks `0–3, 8–15` segfaulted; on `48×36×24` control, $\max|\nabla\cdot\mathbf{B}|\Delta x/B_0 = 0.1781$. | Fixed in `solve_fixed.cpp` (`exp(-dt*ch/(0.18*hmin))` + `isfinite` guards in `sample_B` & main loop): **8.61×** lower `divb_max` (`0.02070`). Upgraded to symmetric Strang split in `solve_fixed_v2.cpp`: **9.70×** lower (`0.01837`). Tasks `4–7` remain segregated in `data/legacy_unpatched/`. |
| **B2** | `solve.cpp:713`, `solve_fixed.cpp:717` | **Medium** | Resistive electric field sign error: `d.ez_res = -eta * jz_mean_y[jm]`. Under $\mathbf{E} = -\mathbf{v}\times\mathbf{B} + \eta\mathbf{J}$, $E_z = (v_y B_x - v_x B_y) + \eta J_z$, so resistive term must be **$+\eta\langle J_z\rangle$** (negative at $y=0$ where $\partial_y B_x > 0 \implies J_z < 0$, matching `ez_lam < 0` and `ez_turb < 0`). | Fixed in `solve_fixed_v2.cpp`; exact post-correction `-ez_res` reported for archived shards in `verify.py` and `summary.json`. |
| **B3** | `solve*.cpp:384–390` | Low–Med | Viscous diffusion applies $\nu\nabla^2(\rho\mathbf{v})$ (momentum Laplacian) rather than Navier–Stokes stress divergence $\nabla\cdot[\rho\nu(\nabla\mathbf{v} + \nabla\mathbf{v}^\top - \frac{2}{3}\mathbf{I}\nabla\cdot\mathbf{v})]$. Differs by $\nu\nabla\rho\cdot\nabla\mathbf{v}$ across the Harris sheet ($\rho \in [1, 1.5]$), though $\nu \le 2\times 10^{-4}$ is small relative to Rusanov numerical diffusion. | Documented scope caveat (unchanged to preserve archived dynamics). |
| **B4** | `solve.cpp:710`, `solve_fixed.cpp:714` | Low | For even $n_y$, index `jm = ny / 2` sits at $y = +0.5\Delta y$, not $y = 0$. `psi` averages `jm-1, jm`, whereas `ez_lam, ez_turb, ez_res` sampled only `jm`. | Fixed in `solve_fixed_v2.cpp` (symmetric average of `jm-1` and `jm`). |
| **B5** | `solve*.cpp:467, 529–532, 556–578` | **Medium** | `measure_lv99` starts pairs at $d_{\mathrm{init}} = 0.5\Delta y$ and fits $\log(\Delta y_{\mathrm{rms}})$ vs. $\log s$ **without subtracting $d_{\mathrm{init}}$**, biasing $\alpha_{\mathrm{raw}}$ sharply downward (even appearing sub-diffusive, $\approx 0.32$, at `320×224×128`). Early exit at $|x| > 0.49 L_x$ drops pairs from `sum_cnt[s]`, leaving only `208/512` (`40.6%`) surviving to $s = L/2$ in the `48×36×24` control. | Excess dispersion $\Delta y_{\mathrm{rms,exc}}(s) = \sqrt{\max(0, \Delta y_{\mathrm{rms}}^2 - d_{\mathrm{init}}^2)}$ and `n_surv` added in `solve_fixed_v2.cpp`; exact quadrature subtraction applied to all 11 archived shards. |
| **B6** | `solve*.cpp:608–623, 929–947` | **Medium** | $\Psi(t) = \frac{1}{2}\langle\int |B_y(x,0,z)|\,dx\rangle_z$ starts at $\Psi(0) = 0.10$ from the large GEM-like trigger, drops by $\sim 98\%$ to $0.0014\text{--}0.0026$ at $t = 4.6\text{--}6.8$, then rebounds to $0.0035\text{--}0.0183$ at $t = 8.0$. Averaging `vrec_psi` over $t \ge 0.6 t_{\max} = 4.8$ mixes decaying transient ($v_{\mathrm{rec}} < 0$) and rebound ($v_{\mathrm{rec}} > 0$), while $E_{\mathrm{mag}}(8)/E_{\mathrm{mag}}(0) = 0.379\text{--}0.424$ (58–62% magnetic energy loss). | Reported separately (`vrec_ss`, `vrec_rise_net`, `vrec_end3`, `em_ratio`); `bx_up_mean` added in `solve_fixed_v2.cpp`. |
| **B7** | `solve*.cpp:642–699, 715–728` | **Medium** | `ez_turb(y)` and `bfluc(y)` subtract only the $(x,z)$-plane mean, so coherent 2D X-point structure ($v_x(x), B_y(x)$) dominates both profiles even at zero noise. | Verified directly (`noise = 0` vs `0.05` differs by `0.0504%`); `by_zfluc_rms` added in `solve_fixed_v2.cpp`. |
| **B8** | Physics setup | **High (regime gap)** | Sub-grid Sweet–Parker layer at $S_L = 10^5$ ($\delta_{\mathrm{SP}} = L/\sqrt{S_L} = 0.00316 < \Delta y = 0.00521$ at `256×192×128`), diffusive minmod/Rusanov flux, large initial trigger, open-$x$ magnetic energy loss, and $t_{\max} = 8.0$ prevent transition to self-generated 3D turbulence ($\Delta z_{\mathrm{rms}}(L/2) \le 9.05\times 10^{-5}$). | Fundamental limitation of existing runs; full `PC-014255` remains open. |
| **B9** | `solve_fixed.cpp:900` | Low | Full-step `psi_decay` applied after both SSP-RK2 stages gives $O(\Delta t)$ splitting error. | Upgraded to symmetric half-step Strang splitting in `solve_fixed_v2.cpp`. |

---

## 4. Audited Production Shards

All 11 completed shards reach $t = 8.0$ with `41` time snapshots, `81` dispersion samples, `n_fieldline_pairs = 4096`, `omp_threads = 128`, exact finite-difference `vrec_psi` identity ($< 10^{-8}$), exact steady-window averages ($t \ge 4.8$), and zero non-finite entries. Tasks `3` (`256×192×128, SL=1e5, Pm=1`) and `8–11` (`256×192×128, SL=3e4, Pm∈{1,2}`) did not complete in the patched run and are absent; legacy tasks `0–3, 8–15` segfaulted before writing output; `smoke_fix_12.json` ($t_{\max}=0.45$, `128` pairs) is excluded.

### 4.1 Primary Patched-Solver Dataset (`solve_fixed.cpp`)

| tid | Grid | $S_L$ | Pm | $v_{\mathrm{SP}}$ | $v_{\mathrm{rec,ss}}$ | $v_{\mathrm{rec,rise}}$ | $v_{\mathrm{rec,end3}}$ | $v_{\mathrm{LV,raw}}$ | $v_{\mathrm{LV,exc}}$ | $\alpha_{\mathrm{raw}}$ | $\alpha_{\mathrm{exc}}$ ($R^2$) | $\Delta z(L/2)$ | $\delta_{\mathrm{in}}$ | $\delta_{\mathrm{st}}$ | $E_{\mathrm{mag}}/E_0$ | $\max\frac{|\nabla\cdot\mathbf{B}|\Delta x}{B_0}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | `256×192×128` | $10^5$ | 1.0 | 0.00316 | +0.00426 | +0.00586 | +0.00900 | 0.01214 | 0.01186 | 0.709 | **0.918** (0.9922) | $8.81\times 10^{-5}$ | 0.1592 | 0.1386 | 0.410 | 0.01107 |
| 1 | `256×192×128` | $10^5$ | 1.0 | 0.00316 | +0.00425 | +0.00586 | +0.00900 | 0.01207 | 0.01179 | 0.754 | **0.973** (0.9978) | $9.05\times 10^{-5}$ | 0.1592 | 0.1386 | 0.410 | 0.01105 |
| 2 | `256×192×128` | $10^5$ | 1.0 | 0.00316 | +0.00425 | +0.00586 | +0.00900 | 0.01171 | 0.01142 | 0.714 | **0.919** (0.9915) | $8.92\times 10^{-5}$ | 0.1592 | 0.1386 | 0.410 | 0.01106 |
| 12 | `192×144×96` | $10^4$ | 1.0 | 0.01000 | +0.00316 | +0.00316 | +0.00453 | 0.01268 | 0.01220 | 0.678 | **0.964** (0.9973) | $6.77\times 10^{-5}$ | 0.1723 | 0.1412 | 0.386 | 0.01157 |
| 13 | `192×144×96` | $10^4$ | 2.0 | 0.01000 | +0.00301 | +0.00301 | +0.00449 | 0.01290 | 0.01242 | 0.675 | **0.959** (0.9942) | $4.97\times 10^{-5}$ | 0.1769 | 0.1459 | 0.379 | 0.01155 |
| 14 | `192×144×96` | $10^4$ | 1.0 | 0.01000 | +0.00316 | +0.00316 | +0.00453 | 0.01330 | 0.01284 | 0.677 | **0.943** (0.9893) | $6.66\times 10^{-5}$ | 0.1723 | 0.1412 | 0.386 | 0.01157 |
| 15 | `192×144×96` | $10^4$ | 2.0 | 0.01000 | +0.00302 | +0.00302 | +0.00450 | 0.01252 | 0.01203 | 0.685 | **0.985** (0.9975) | $5.07\times 10^{-5}$ | 0.1769 | 0.1459 | 0.379 | 0.01155 |

Across three independent random seeds at `256×192×128` (`tid = 0, 1, 2`), `psi_end`, `vrec_ss`, `vrec_rise`, `d_in`, `d_st`, and `e_mag` agree to $< 0.2\%$. Note also that for `tid = 12–15`, the raw `ez_res` sign bug gave `ez_lam + ez_turb + ez_res_orig ≈ +2.1×10⁻⁴ to +3.0×10⁻⁴` (spurious near-cancellation with wrong sign), whereas correcting to `+eta <J_z>` yields `ez_lam + ez_turb - ez_res_orig ≈ -2.17×10⁻³` (all three Ohm's-law terms negative).

### 4.2 Segregated Legacy-Unpatched Shards (`data/legacy_unpatched/`, `solve.cpp`)

These four `320×224×128` shards ran with unpatched `solve.cpp` (bug **B1**). They are **not** mixed into the primary dataset and are retained strictly for audit transparency:

| tid | Grid | $S_L$ | Pm | $v_{\mathrm{rec,ss}}$ | $v_{\mathrm{rec,rise}}$ | $v_{\mathrm{rec,end3}}$ | $v_{\mathrm{LV,raw}}$ | $v_{\mathrm{LV,exc}}$ | $\alpha_{\mathrm{raw}}$ | $\alpha_{\mathrm{exc}}$ ($R^2$) | $\Delta z(L/2)$ | $\delta_{\mathrm{in}}$ | $\delta_{\mathrm{st}}$ | $E_{\mathrm{mag}}/E_0$ | $\max\frac{|\nabla\cdot\mathbf{B}|\Delta x}{B_0}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | `320×224×128` | $10^5$ | 1.0 | −0.00038 | +0.00169 | +0.00227 | 0.00428 | 0.00365 | 0.322 | **0.890** (0.9781) | $1.80\times 10^{-5}$ | 0.1914 | 0.1782 | 0.424 | 0.00973 |
| 5 | `320×224×128` | $10^5$ | 2.0 | −0.00026 | +0.00175 | +0.00251 | 0.00449 | 0.00390 | 0.317 | **0.893** (0.9936) | $2.04\times 10^{-5}$ | 0.1917 | 0.1767 | 0.424 | 0.00974 |
| 6 | `320×224×128` | $10^5$ | 1.0 | −0.00038 | +0.00169 | +0.00227 | 0.00438 | 0.00377 | 0.298 | **0.822** (0.9850) | $3.47\times 10^{-5}$ | 0.1914 | 0.1782 | 0.424 | 0.00973 |
| 7 | `320×224×128` | $10^5$ | 2.0 | −0.00026 | +0.00176 | +0.00252 | 0.00454 | 0.00395 | 0.332 | **0.907** (0.9923) | $1.80\times 10^{-5}$ | 0.1917 | 0.1766 | 0.424 | 0.00974 |

Removing $d_{\mathrm{init}} = 0.5\Delta y = 0.002232$ turns the apparent "sub-diffusive" raw exponent $\alpha_{\mathrm{raw}} \approx 0.30\text{--}0.33$ into $\alpha_{\mathrm{exc}} \approx 0.82\text{--}0.91$, matching the same linear/ballistic regime as the primary shards. Moreover, `vrec_end3` drops nearly **4×** from `256×192×128` (`0.00900`) to `320×224×128` (`0.00227`), demonstrating strong grid and/or solver-variant non-convergence.

---

## 5. Local Differential Verification (`data/local_checks.json.gz`)

Six matched runs at `48×36×24` ($S_L = 10^4$, $\mathrm{Pm} = 1$, $t_{\max} = 8.0$, `512` pairs, `seed = 42`, `4` OpenMP threads) directly isolate every bug fix and physics claim:

| Run | Solver | `pert_noise` | `cfl` | Steps | $\Psi(8)$ | $E_{\mathrm{mag}}(8)$ | $\max\frac{|\nabla\cdot\mathbf{B}|\Delta x}{B_0}$ | $E_{z,\mathrm{lam}}$ | $E_{z,\mathrm{turb}}$ | $E_{z,\mathrm{res}}$ | $B_{x,\mathrm{up}}(8)$ | $n_{\mathrm{surv}}(L/2)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `orig_n005` | `solve.cpp` | 0.005 | 0.30 | 1618 | 0.013191 | 0.05808 | **0.17811** | −6.76e−4 | −2.23e−3 | +4.33e−4 | — | — |
| `fixed_n005` | `solve_fixed.cpp` | 0.005 | 0.30 | 1592 | 0.012513 | 0.05550 | **0.02070** | −5.84e−4 | −2.51e−3 | +5.28e−4 | — | — |
| `v2_n005` | `solve_fixed_v2.cpp` | 0.005 | 0.30 | 1597 | 0.013594 | 0.05209 | **0.01837** | −5.16e−4 | −2.81e−3 | **−4.96e−4** | **0.3077** | **208/512** |
| `v2_n0` | `solve_fixed_v2.cpp` | 0.0 | 0.30 | 1597 | 0.013595 | 0.05209 | 0.01837 | −5.16e−4 | −2.81e−3 | −4.96e−4 | 0.3077 | 208/512 |
| `v2_n05` | `solve_fixed_v2.cpp` | 0.05 | 0.30 | 1598 | 0.013588 | 0.05210 | 0.01842 | −5.15e−4 | −2.81e−3 | −4.96e−4 | 0.3077 | 207/512 |
| `v2_cfl015` | `solve_fixed_v2.cpp` | 0.005 | 0.15 | 3193 | 0.013525 | 0.05230 | 0.01851 | −5.20e−4 | −2.79e−3 | −4.98e−4 | 0.3077 | 208/512 |

Auxiliary unarchived `64×48×32` checks (`SL=1e4, Pm=1, tmax=8.0, n_pairs=256`, logged during audit) showed the exact same pattern: `solve.cpp` vs `solve_fixed.cpp` dropped `divb_max` from `0.1820` to `0.01755` (`10.4×`), `noise ∈ {0, 0.005, 0.05}` gave identical `psi_end = 7.001e-3–7.019e-3` and `em_end = 0.0870`, and `cfl = 0.15` agreed within `3.2%` on `psi_end` and `0.7%` on `em_end`. Only the archived `48×36×24` bundle (`data/local_checks.json.gz`) is asserted inside `verify.py`.

---

## 6. Literature Comparison

- **Ming & Russell (2026), arXiv:2611.09354** (*Existence of Distinct Strong and Weak Shear Regimes of Self-Generated Turbulent Magnetic Reconnection*, ApJL accepted): reports distinct weak-shear/guide-field ($\sim 0.01\,V_A$, flux-rope-mediated) and strong-shear/antiparallel ($\sim 0.03\,V_A$, broadened corrugated layer sustained by fluctuation EMF) regimes at $S_L = 10^5$ without external forcing. Our audited runs remain at $0.003\text{--}0.009\,V_A$ without developing 3D turbulence, so they do not yet test the $0.03\,V_A$ regime.
- **Beg, Russell & Hornig (2022), arXiv:2209.04492** (*Evolution, structure and topology of self-generated turbulent reconnection layers*, ApJ 940, 94): finds two characteristic layer thicknesses differing by $\sim 6\times$, with the effective reconnection rate governed by the **inner** turbulent-EMF scale rather than the wider **outer** stochastic layer. Our runs show the opposite ordering ($\delta_{\mathrm{stoch}}/\delta_{\mathrm{inner}} = 0.82\text{--}0.87$ primary; $0.92\text{--}0.93$ legacy), confirming coherent 2D profile confounding.
- **Beresnyak (2017), arXiv:1301.7424** (*Three-dimensional Spontaneous Magnetic Reconnection*, ApJ 834, 47): finds a spontaneous fast reconnection rate converging to $\sim 0.015\,v_A$ and estimates $0.018\,C_{\mathrm{LV}}^3 v_{Ay}$ (matching at $C_{\mathrm{LV}} = 0.94$). By contrast, the ratio `implied_C_LV_ratio` computed by `solve.cpp` simply divides `vrec_psi` by `dy_rms(L/2)/L`, yielding $0.23\text{--}0.36$ (`t >= 4.8`) or $0.35\text{--}0.79$ (`end3, excess`) in a non-turbulent laminar divergence state — **not** directly comparable to Beresnyak's $C_{\mathrm{LV}}$.
- **Lazarian & Vishniac (1999), astro-ph/9811037** (*Reconnection in a Weakly Stochastic Field*, ApJ 517, 700), **Kowal, Lazarian, Vishniac & Otmianowska-Mazur (2009), arXiv:0903.2052** (*Numerical Tests of Fast Reconnection in Weakly Stochastic Magnetic Fields*, ApJ), and **Eyink et al. (2013), *Nature* 497, 466–469** (*Flux-freezing breakdown in high-conductivity magnetohydrodynamic turbulence*): establish that resistivity-independent fast reconnection relies on stochastic field-line wandering and Richardson superdiffusion ($\Delta_{\mathrm{rms}}(s) \propto s^{3/2}$, $\alpha = 1.5$). After removing $d_{\mathrm{init}}$, all 11 audited shards yield $\alpha_{\mathrm{exc}} \in [0.822, 0.985]$ (linear/ballistic shear divergence, not Richardson $1.5$).

---

## 7. Next Steps Required to Resolve `PC-014255`

1. Re-run `tasks 3–11` with `solve_fixed_v2.cpp` (or better, a constrained-transport higher-order Riemann solver such as HLLD + CT with WENO/PPM to sharply reduce numerical diffusivity and keep $\delta_{\mathrm{SP}}$ resolved at $S_L = 10^5$).
2. Replace zero-gradient $x$-outflow and conducting $y$-walls with boundary conditions that preserve upstream $B_x$ and $V_A$, use a genuinely weak non-disruptive initial trigger (or two merging flux tubes per Beg et al. 2022 / Ming & Russell 2026), and integrate past the onset of genuine 3D instability until $v_{\mathrm{rec},\Psi}$ reaches a true quasi-steady plateau with `by_zfluc_rms` growing far above `noise = 0`.
3. Define `ez_turb` and `bfluc` using $z$-fluctuations (not $(x,z)$-plane-mean subtraction), normalize rates by the instantaneous upstream $B_{x,\mathrm{up}} V_{A,\mathrm{up}}$, and trace field-line pairs from fixed interior seeds with uniform arc-length survival.
