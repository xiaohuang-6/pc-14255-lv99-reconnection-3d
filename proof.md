# PC-014255 Audit, Solver Repairs, and Revision-1 Diagnostics

## 1. Problem Statement (`PC-014255`)

In 3D resistive MHD at Lundquist number $S_L = L V_A / \eta = 10^5$ with zero guide field ($B_g = 0$) and self-generated turbulence (no imposed external forcing), two initially antiparallel flux tubes reconnect at a quasi-steady flux-transfer rate of roughly $0.03\,V_A$ (Ming & Russell 2026, arXiv:2611.09354). The open question asks whether the Lazarian–Vishniac (LV99) field-line-wandering mechanism accounts quantitatively for both the effective exhaust width and this independently measured flux-transfer rate in the antiparallel configuration, while distinguishing the inner turbulent-EMF thickness from the outer stochastic layer thickness (Beg, Russell & Hornig 2022, arXiv:2209.04492).

**Scope of this submission (revision-1):** This is a **partial baseline-audit and solver-repair contribution**. It verifies 11 completed 3D resistive-MHD shards (7 primary patched-solver runs + 4 segregated legacy-unpatched runs), identifies and fixes concrete solver and diagnostic bugs, provides both the archived `48×36×24` differential suite (`data/local_checks.json.gz`) and a targeted revision-1 diagnostic suite (`data/recheck_diagnostics.json.gz`), and documents why the existing runs remain quasi-2.5D and non-turbulent. It explicitly withdraws earlier overclaims regarding (1) box-contained $|B_y|$ flux derivatives as reconnection rates, (2) intrinsic linear/ballistic field-line divergence ($\alpha_{\mathrm{exc}} \approx 1$), and (3) explicit stiffness / generality of the Dedner GLM damping reduction. The open question remains **open**.

---

## 2. Governing System and Discretization (`solve.cpp` / `solve_fixed.cpp` / `solve_fixed_v2.cpp`)

The code evolves the 8-variable isothermal compressible resistive–viscous MHD system with Dedner hyperbolic–parabolic GLM divergence cleaning on $(x, y, z) \in [-L_x/2, L_x/2] \times [-L_y/2, L_y/2] \times [0, L_z]$ with $(L_x, L_y, L_z) = (1.0, 1.0, 0.5)$:

$$\mathbf{U} = (\rho, \rho v_x, \rho v_y, \rho v_z, B_x, B_y, B_z, \psi_{\mathrm{GLM}})^\top, \qquad p_T = c_s^2 \rho + \tfrac{1}{2}|\mathbf{B}|^2,$$

with $c_s = 1.0$, $B_0 = 1.0$, $\rho_0 = 1.0$ ($V_A = 1.0$, plasma $\beta = 2 c_s^2 / V_A^2 = 2$), $\eta = L_x V_A / S_L$, $\nu = \mathrm{Pm}\,\eta$.

- **Flux verification:** `phys_flux` matches conservative isothermal MHD in Heaviside–Lorentz units ($\mu_0 = 1$), with induction flux $F_d(B_k) = v_d B_k - v_k B_d$ satisfying $\partial_t \mathbf{B} = \nabla \times (\mathbf{v}\times\mathbf{B}) - \nabla\psi_{\mathrm{GLM}}$, and $\partial_t \psi_{\mathrm{GLM}} + c_h^2 \nabla\cdot\mathbf{B} = -(c_h^2 / c_p^2)\psi_{\mathrm{GLM}}$.
- **Fast magnetosonic wave speed:** $c_f = \sqrt{\frac{1}{2}\!\left[(c_s^2 + B^2/\rho) + \sqrt{(c_s^2 + B^2/\rho)^2 - 4 c_s^2 B_n^2/\rho}\right]}$ with local Lax–Friedrichs (Rusanov) dissipation $s_{\max} = \max(s_L, s_R, c_h)$ and $c_h = 0.5 \max_{\Omega} s$.
- **Boundary conditions:** periodic in $z$; conducting free-slip impermeable walls in $y$ ($v_y, B_y, \psi_{\mathrm{GLM}}$ odd; $\rho, v_x, v_z, B_x, B_z$ even); zero-gradient outflow in $x$.
- **Initial condition:** pressure-balanced Harris sheet $B_{x0} = B_0 \tanh(y/\delta_0)$, $\rho = \rho_0 + \frac{1}{2} B_0^2 \mathrm{sech}^2(y/\delta_0)/c_s^2$ ($\delta_0 = 0.04 L_x$), plus a large GEM-like perturbation (`pert_gem = 0.05`, giving $|B_{y,\max}| = 2\pi \cdot 0.05 B_0 \approx 0.314 B_0$ and $\Psi_{\mathrm{box}}(0) = 0.10$) modulated by $1 + 0.1 \cos(2\pi z/L_z)$, plus localized uniform velocity noise of amplitude `pert_noise = 0.005`.
  - Divergence check on initial magnetic perturbation: $\partial_x(\delta B_x) + \partial_y(\delta B_y) = 2\pi^2 (\mathrm{pert\_gem}) B_0 (L_x L_y)^{-1} \sin(2\pi x/L_x)\sin(\pi y/L_y) \cdot (1 - 1) = 0$, and $\delta B_z = 0$, so the $z$-modulation preserves $\nabla\cdot\delta\mathbf{B} = 0$ exactly.

---

## 3. Line-by-Line Code Audit and Bug Fixes (Corrected in Revision-1)

| ID | Location | Severity | Defect (Revised) | Status |
|---|---|---|---|---|
| **B1** | `solve.cpp:330, 879` | **High** | `cp2_inv = 1/(0.18 * hmin * 1.0)` yields `psi_damp = ch^2 / (0.18 * hmin)` instead of the intended Dedner rate `ch / (0.18 * hmin)`. **Correction:** Because $s_{\max} \le 1.72$ and hence $c_h = 0.5 s_{\max} \le 0.86 < 1$ across all verified controls, the original damping rate is **smaller (weaker), not stiffer**, than intended by a factor of $c_h$, and $\Delta t \cdot \mathrm{psi\_damp} \le 0.676 < 0.8333 < 2.0$ (SSP-RK2 real-axis explicit stability limit). On the specific `48×36×24`, `cfl=0.30` control ($dz = dx = h_{\min}$), this under-damped coupled GLM system exhibits transient $|\psi_{\mathrm{GLM}}|$ growth to `1.056` (`divb_max = 0.17811` at `diag=0.40`; `0.19294` at `diag=0.25`); it does **not** occur on `48×36×8`, `48×36×16`, or `48×36×24` at `cfl=0.15` (Section 5.3). | Operator-split exponential decay + `isfinite` guards added in `solve_fixed.cpp` (`0.02070` on `48×36×24`; `0.02067` vs `0.01681` on `48×36×8`). Symmetric Strang splitting in `solve_fixed_v2.cpp` (`0.01837` at `diag=0.20` on `48×36×24`; `0.01799` on `48×36×8`). Tasks `4–7` segregated in `data/legacy_unpatched/`. |
| **B2** | `solve.cpp:713`, `solve_fixed.cpp:717` | **Medium** | Resistive electric field sign error: `d.ez_res = -eta * jz_mean_y[jm]`. Under $\mathbf{E} = -\mathbf{v}\times\mathbf{B} + \eta\mathbf{J}$, $E_z = (v_y B_x - v_x B_y) + \eta J_z$, so the resistive term must be $+\eta\langle J_z\rangle$. Note that `ez_lam`, `ez_turb`, `ez_res` in the archived code are averaged over all $x$ at $y=0$, not evaluated at the X-line $(0,0)$. | Fixed in `solve_fixed_v2.cpp`; post-correction `-ez_res` noted for archived shards. |
| **B3** | `solve*.cpp:384–390` | Low–Med | Viscous diffusion applies $\nu\nabla^2(\rho\mathbf{v})$ rather than Navier–Stokes stress divergence $\nabla\cdot[\rho\nu(\nabla\mathbf{v} + \nabla\mathbf{v}^\top - \frac{2}{3}\mathbf{I}\nabla\cdot\mathbf{v})]$. Differs by $\nu\nabla\rho\cdot\nabla\mathbf{v}$ across the Harris sheet ($\rho \in [1, 1.5]$). | Documented scope caveat (unchanged to preserve archived dynamics). |
| **B4** | `solve.cpp:710`, `solve_fixed.cpp:714` | Low | For even $n_y$, index `jm = ny / 2` sits at $y = +0.5\Delta y$, not $y = 0$. `psi` averages `jm-1, jm`, whereas `ez_lam, ez_turb, ez_res` sampled only `jm`. | Fixed in `solve_fixed_v2.cpp` (symmetric average of `jm-1` and `jm`). |
| **B5** | `solve*.cpp:467, 529–532, 556–578` | **High (diagnostic)** | `measure_lv99` starts pairs at fixed $d_{\mathrm{init}} = 0.5\Delta y$, drops exiting pairs (`208/512 = 40.6%` survive to $s=L/2$ in `48×36×24`), and quadrature subtraction $\sqrt{\Delta y_{\mathrm{rms}}^2 - d_{\mathrm{init}}^2}$ is invalid for coherent sheared / separatrix-straddling field lines. **Revision-1:** Multi-separation sweeps (`0.005 dy` to `2.0 dy`) prove both $\alpha_{\mathrm{exc}}$ and $\Delta y_{\mathrm{exc}}(L/2)$ depend strongly on $d_{\mathrm{init}}$ (Section 5.2), and archived `local_checks.json.gz` `v2` controls themselves give $\alpha_{\mathrm{exc}} = 1.2716\text{--}1.2755$ (not $\approx 1$). | Intrinsic $\alpha_{\mathrm{exc}} \approx 1$ claim **withdrawn**; multi-separation diagnostics documented in `data/recheck_diagnostics.json.gz`. |
| **B6** | `solve*.cpp:608–623, 929–947` | **High (diagnostic)** | $\Psi_{\mathrm{box}}(t) = \frac{1}{2}\langle\int |B_y(x,0,z)|\,dx\rangle_z$ measures only the $|B_y|$ flux **still inside the box**. With open $x$-boundaries, $d\Phi_y^+/dt = [-E_z^{\mathrm{eff}}(0,0)] - [-E_z^{\mathrm{eff}}(+L_x/2,0)]$, so `dpsi_box_dt` equals the X-line rate *minus* outflow loss (and $|B_y|$ folds sign reversals). It also mixes the large initial GEM transient (`Psi_box(0) = 0.10`) and 58–62% magnetic-energy loss over $t\in[0,8]$. | All `vrec_ss/rise/end3` relabeled `dpsi_box_dt_*`; comparisons to `0.03 V_A` and `dy_rms(L/2)/L` **removed**; upstream $B_x$ flux loss `-dPhi_x0/dt` and X-line $E_z(0,0)$ measured in `data/recheck_diagnostics.json.gz` (Section 5.1). |
| **B7** | `solve*.cpp:642–699, 715–728` | **Medium** | `ez_turb(y)` and `bfluc(y)` subtract only the $(x,z)$-plane mean, so coherent 2D X-point structure ($v_x(x), B_y(x)$) dominates both profiles even at zero noise. | Verified directly (`noise = 0` vs `0.05` shifts `psi_end` by `0.0504%`); `by_zfluc_rms` added in `solve_fixed_v2.cpp`. |
| **B8** | Physics setup | **High (regime gap)** | Sub-grid Sweet–Parker layer at $S_L = 10^5$ ($\delta_{\mathrm{SP}} = L/\sqrt{S_L} = 0.00316 < \Delta y = 0.00521$ at `256×192×128`), diffusive minmod/Rusanov flux, large initial trigger, open-$x$ flux/energy loss, and $t_{\max} = 8.0$ prevent transition to self-generated 3D turbulence ($\Delta z_{\mathrm{rms}}(L/2) \le 9.05\times 10^{-5}$). | Fundamental limitation of existing runs; full `PC-014255` remains open. |
| **B9** | `solve_fixed.cpp:912, 925` | Low–Med | `solve_fixed.cpp` applies full-step `exp(-dt * ch / (cr_glm * hmin))` **twice** per step (once after each SSP-RK2 stage), yielding $2\times$ the intended damping rate per step and $O(\Delta t)$ splitting error. | Corrected to symmetric half-step Strang splitting `exp(-0.5 * dt * ch / (cr_glm * hmin))` before/after SSP-RK2 in `solve_fixed_v2.cpp`. |

---

## 4. Audited Production Shards

All 11 completed shards reach $t = 8.0$ with `41` time snapshots, `81` dispersion samples, `n_fieldline_pairs = 4096`, `omp_threads = 128`, exact finite-difference `dpsi_box_dt` consistency ($< 10^{-6}$), and zero non-finite entries. Tasks `3` and `8–11` did not complete in the patched run; legacy tasks `0–3, 8–15` segfaulted before writing output; `smoke_fix_12.json` ($t_{\max}=0.45$, `128` pairs) is excluded.

> **Important (revision-1):** Neither upstream $B_x$ flux $\Phi_x(0,t)$ nor X-line $E_z(0,0)$ was archived in these 11 shards. The columns `dpsi_ss` ($t \ge 4.8$), `dpsi_rise` (post-minimum net slope), and `dpsi_end3` (last 3 snapshots) are strictly **box-contained $|B_y|$ flux derivatives** — **not** X-line reconnection rates — and are **not** compared to `0.03 V_A` or to `dy_rms(L/2)/L`. Likewise, `alpha_raw` and `alpha_exc` are single-separation ($d_{\mathrm{init}} = 0.5\Delta y$) OLS slopes shown strictly to document fit-window and archived-file arithmetic; they are **not** claimed to represent an intrinsic power law.

### 4.1 Primary Patched-Solver Dataset (`solve_fixed.cpp`)

| tid | Grid | $S_L$ | Pm | `dpsi_ss` | `dpsi_rise` | `dpsi_end3` | $\alpha_{\mathrm{raw}}$ (`[0.2,0.8]`) | $\alpha_{\mathrm{exc}}$ (`[0.2,0.8]`) | $\alpha_{\mathrm{exc}}$ (`[0.05,0.2]`) | $\alpha_{\mathrm{exc}}$ (`[0.5,1.0]`) | $\Delta z(L/2)$ | $\delta_{\mathrm{in}}$ | $\delta_{\mathrm{st}}$ | $E_{\mathrm{mag}}/E_0$ | $\max\frac{|\nabla\cdot\mathbf{B}|\Delta x}{B_0}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | `256×192×128` | $10^5$ | 1.0 | +0.00426 | +0.00586 | +0.00900 | 0.709 | 0.918 | 0.696 | 1.059 | $8.81\times 10^{-5}$ | 0.1592 | 0.1386 | 0.410 | 0.01107 |
| 1 | `256×192×128` | $10^5$ | 1.0 | +0.00425 | +0.00586 | +0.00900 | 0.754 | 0.973 | 0.664 | 1.004 | $9.05\times 10^{-5}$ | 0.1592 | 0.1386 | 0.410 | 0.01105 |
| 2 | `256×192×128` | $10^5$ | 1.0 | +0.00425 | +0.00586 | +0.00900 | 0.714 | 0.919 | 0.734 | 1.056 | $8.92\times 10^{-5}$ | 0.1592 | 0.1386 | 0.410 | 0.01106 |
| 12 | `192×144×96` | $10^4$ | 1.0 | +0.00316 | +0.00316 | +0.00453 | 0.678 | 0.964 | 0.718 | 0.983 | $6.77\times 10^{-5}$ | 0.1723 | 0.1412 | 0.386 | 0.01157 |
| 13 | `192×144×96` | $10^4$ | 2.0 | +0.00301 | +0.00301 | +0.00449 | 0.675 | 0.959 | 0.549 | 0.997 | $4.97\times 10^{-5}$ | 0.1769 | 0.1459 | 0.379 | 0.01155 |
| 14 | `192×144×96` | $10^4$ | 1.0 | +0.00316 | +0.00316 | +0.00453 | 0.677 | 0.943 | 0.661 | 1.000 | $6.66\times 10^{-5}$ | 0.1723 | 0.1412 | 0.386 | 0.01157 |
| 15 | `192×144×96` | $10^4$ | 2.0 | +0.00302 | +0.00302 | +0.00450 | 0.685 | 0.985 | 0.517 | 0.900 | $5.07\times 10^{-5}$ | 0.1769 | 0.1459 | 0.379 | 0.01155 |

Across three independent seeds at `256×192×128` (`tid = 0, 1, 2`), `psi_box_end`, `dpsi_ss`, `dpsi_rise`, `d_in`, `d_st`, and `e_mag` agree to $< 0.2\%$. Note that for `tid = 12–15`, the archived `ez_res` sign bug flipped the sign of the $x$-averaged resistive term relative to `ez_lam` and `ez_turb`.

### 4.2 Segregated Legacy-Unpatched Shards (`data/legacy_unpatched/`, `solve.cpp`)

These four `320×224×128` shards ran with unpatched `solve.cpp` (bug **B1**). They are **not** mixed into the primary dataset and are retained strictly for audit transparency:

| tid | Grid | $S_L$ | Pm | `dpsi_ss` | `dpsi_rise` | `dpsi_end3` | $\alpha_{\mathrm{raw}}$ (`[0.2,0.8]`) | $\alpha_{\mathrm{exc}}$ (`[0.2,0.8]`) | $\alpha_{\mathrm{exc}}$ (`[0.05,0.2]`) | $\alpha_{\mathrm{exc}}$ (`[0.5,1.0]`) | $\Delta z(L/2)$ | $\delta_{\mathrm{in}}$ | $\delta_{\mathrm{st}}$ | $E_{\mathrm{mag}}/E_0$ | $\max\frac{|\nabla\cdot\mathbf{B}|\Delta x}{B_0}$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | `320×224×128` | $10^5$ | 1.0 | −0.00038 | +0.00169 | +0.00227 | 0.322 | 0.890 | 0.523 | 0.935 | $1.80\times 10^{-5}$ | 0.1914 | 0.1782 | 0.424 | 0.00973 |
| 5 | `320×224×128` | $10^5$ | 2.0 | −0.00026 | +0.00175 | +0.00251 | 0.317 | 0.893 | 0.709 | 1.089 | $2.04\times 10^{-5}$ | 0.1917 | 0.1767 | 0.424 | 0.00974 |
| 6 | `320×224×128` | $10^5$ | 1.0 | −0.00038 | +0.00169 | +0.00227 | 0.298 | 0.822 | 0.616 | 1.095 | $3.47\times 10^{-5}$ | 0.1914 | 0.1782 | 0.424 | 0.00973 |
| 7 | `320×224×128` | $10^5$ | 2.0 | −0.00026 | +0.00176 | +0.00252 | 0.332 | 0.907 | 0.590 | 1.071 | $1.80\times 10^{-5}$ | 0.1917 | 0.1766 | 0.424 | 0.00974 |

Even at fixed $d_{\mathrm{init}} = 0.5\Delta y$, $\alpha_{\mathrm{exc}}$ shifts systematically across arc-length fit windows (`0.517–0.734` on `[0.05, 0.2]` vs. `0.900–1.095` on `[0.5, 1.0]` across all 11 shards), showing the curve is not a clean single power law.

---

## 5. Archived Controls and Revision-1 Targeted Reruns

### 5.1 Upstream $B_x$ Flux Loss at $x=0$, X-Line $E_z(0,0)$, and Numerical Dissipation (`data/recheck_diagnostics.json.gz`)

Using Faraday's law in Heaviside–Lorentz units:
$$\partial_t B_x = -\partial_y E_z + \partial_z E_y \implies -\frac{d\Phi_x^+}{dt} = -E_z^{\mathrm{eff}}(0,0) + E_z^{\mathrm{eff}}(0, +L_y/2),$$
$$\partial_t B_y = \partial_x E_z - \partial_z E_x \implies \frac{d\Phi_y^+}{dt} = \left[-E_z^{\mathrm{eff}}(0,0)\right] - \left[-E_z^{\mathrm{eff}}(+L_x/2,0)\right],$$
where $\Phi_x(0,t) = \frac{1}{2}[\langle\int_0^{L_y/2} B_x(0,y,z)\,dy\rangle_z - \langle\int_{-L_y/2}^0 B_x(0,y,z)\,dy\rangle_z]$ (interpolated to $x=0$ from `i_mid-1, i_mid`). Unlike `dPsi_box/dt`, `-dPhi_x0/dt` captures the total upstream flux loss at $x=0$ including both resistive and numerical dissipation (up to the small wall residual $E_z(0, +L_y/2)$ sampled half a cell inside the conducting wall, where exact $v_y=B_y=J_z=0$).

Mean values over $t \ge 4.8$ (`solve_fixed_v2.cpp`, $S_L=10^4$, $\mathrm{Pm}=1$, $t_{\max}=8.0$, `seed=42`, `diag_interval=0.25`):

| Run | $\Phi_x(0,0)\to\Phi_x(0,8)$ | `-dPhi_x0/dt` | `-E_z(0,0)` (4-cell) | `-E_{z,res}(0,0)` | `E_z(0,+L_y/2)` | Inferred `-E_{z,num}` | `-E_z(+L_x/2,0)` | `dPsi_box/dt` | `by_pos_frac(x>0, t=8)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `v2_48_36_24` | `0.42319 → 0.15156` | **+0.01953** | +0.00174 | +0.00062 | −8.35e−4 | **+0.01863** | +0.00850 | +0.00028 | 1.00 |
| `v2_48_36_8` | `0.42319 → 0.15156` | **+0.01953** | +0.00174 | +0.00062 | −8.33e−4 | **+0.01863** | +0.00849 | +0.00028 | 1.00 |
| `v2_96_72_8` | `0.42250 → 0.24082` | **+0.01090** | +0.00148 | +0.00105 | −8.06e−5 | **+0.00951** | +0.00440 | −0.00049 | **0.54** |

Key takeaways:
1. `dPsi_box/dt` (`+0.00028` at `48×36`, `−0.00049` at `96×72`) is **not** a measure of the X-line rate: open-$x$ outflow flux `-E_z(+L_x/2, 0)` cancels nearly all of it, and at `96×72×8` $B_y$ even changes sign over nearly half of $x > 0$ (`by_pos_frac = 0.54`).
2. Comparing `-dPhi_x0/dt` against explicit `-E_z(0,0) + E_z(0,+L_y/2)` shows **Rusanov/minmod numerical dissipation dominates** on these coarse grids: inferred `-E_{z,num} = -dPhi_x0/dt - (-E_z(0,0)) - E_z(0,+L_y/2)` drops nearly **$2\times$** (`+0.01863 → +0.00951`) when halving $(\Delta x, \Delta y)$ from `48×36` to `96×72`, while explicit `-E_{z,res}(0,0)` increases (`+0.00062 → +0.00105`) and the off-center 4-cell ideal residual shrinks (`+0.00112 → +0.00043`). Because $|\psi_{\mathrm{GLM}}| \le 0.0026$, GLM cleaning contributes negligibly to this gap.
3. Because `-dPhi_x0/dt` on these coarse grids is dominated by numerical dissipation (and is absent from the archived 11 production shards), **no comparison against Ming & Russell's `~0.03 V_A` or against $\Delta y_{\mathrm{rms}}(L/2)/L$ is made**.

### 5.2 Multi-Separation Field-Line Dispersion & Archived `v2` Controls

First, the previously omitted `data/local_checks.json.gz` `solve_fixed_v2.cpp` `48×36×24` controls at $d_{\mathrm{init}} = 0.5\Delta y$ give:

| Run (`local_checks.json.gz`) | `pert_noise` | `cfl` | `psi_box(8)` | `e_mag(8)` | `divb_max` | `ez_lam` | `ez_turb` | `ez_res` | `bx_up(8)` | `n_surv(L/2)` | $\alpha_{\mathrm{raw}}$ | $\alpha_{\mathrm{exc}}$ (`0.5 dy`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `orig_n005` (`solve.cpp`) | 0.005 | 0.30 | 0.013191 | 0.05808 | **0.17811** | −6.76e−4 | −2.23e−3 | +4.33e−4 | — | — | 0.685 | — |
| `fixed_n005` (`solve_fixed.cpp`) | 0.005 | 0.30 | 0.012513 | 0.05550 | **0.02070** | −5.84e−4 | −2.51e−3 | +5.28e−4 | — | — | 0.633 | — |
| `v2_n005` (`solve_fixed_v2.cpp`) | 0.005 | 0.30 | 0.013594 | 0.05209 | **0.01837** | −5.16e−4 | −2.81e−3 | −4.96e−4 | 0.3077 | 208/512 | 0.685 | **1.2741** |
| `v2_n0` (`solve_fixed_v2.cpp`) | 0.0 | 0.30 | 0.013595 | 0.05209 | 0.01837 | −5.16e−4 | −2.81e−3 | −4.96e−4 | 0.3077 | 208/512 | 0.685 | **1.2733** |
| `v2_n05` (`solve_fixed_v2.cpp`) | 0.05 | 0.30 | 0.013588 | 0.05210 | 0.01842 | −5.15e−4 | −2.81e−3 | −4.96e−4 | 0.3077 | 207/512 | 0.684 | **1.2755** |
| `v2_cfl015` (`solve_fixed_v2.cpp`) | 0.005 | 0.15 | 0.013525 | 0.05230 | 0.01851 | −5.20e−4 | −2.79e−3 | −4.98e−4 | 0.3077 | 208/512 | 0.677 | **1.2716** |

Tracing the **identical final snapshot and seed set** (`n_pairs = 512`, `seed = 42`) across initial separations $d_{\mathrm{init}}/\Delta y$ from `0.005` to `2.0` (`data/recheck_diagnostics.json.gz`):

**`v2_48_36_24` (`dy = 0.027778`, `n_common_surv = 136`):**

| $d_{\mathrm{init}}/\Delta y$ | $d_{\mathrm{init}}$ | $\Delta y_{\mathrm{rms}}(L/2)$ | $\Delta y_{\mathrm{exc}}(L/2)$ | $\alpha_{\mathrm{raw}}$ | $\alpha_{\mathrm{exc}}$ ($R^2$) | $\alpha_{\mathrm{exc,common}}$ | $n_{\mathrm{surv}}(L/2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.000139 | 0.008130 | 0.008128 | 2.090 | **2.216** (0.9745) | 2.198 | 226 |
| 0.010 | 0.000278 | 0.008163 | 0.008158 | 1.815 | **2.053** (0.9902) | 2.039 | 225 |
| 0.020 | 0.000556 | 0.015331 | 0.015321 | 1.427 | **1.510** (0.9985) | 1.379 | 225 |
| 0.050 | 0.001389 | 0.018683 | 0.018631 | 1.180 | **1.326** (0.9956) | 1.308 | 223 |
| 0.100 | 0.002778 | 0.028223 | 0.028086 | 1.134 | **1.389** (0.9967) | 1.351 | 222 |
| 0.200 | 0.005556 | 0.025869 | 0.025266 | 0.955 | **1.275** (0.9944) | 1.196 | 215 |
| 0.500 | 0.013889 | 0.030541 | 0.027200 | 0.685 | **1.274** (0.9955) | 0.935 | 208 |
| 1.000 | 0.027778 | 0.041894 | 0.031360 | 0.518 | **1.246** (0.9967) | 0.692 | 182 |
| 2.000 | 0.055556 | 0.066341 | 0.036259 | 0.379 | **1.137** (0.9984) | 0.377 | 136 |

**`v2_96_72_8` (`dy = 0.013889`, `n_common_surv = 239`):**

| $d_{\mathrm{init}}/\Delta y$ | $d_{\mathrm{init}}$ | $\Delta y_{\mathrm{rms}}(L/2)$ | $\Delta y_{\mathrm{exc}}(L/2)$ | $\alpha_{\mathrm{raw}}$ | $\alpha_{\mathrm{exc}}$ ($R^2$) | $\alpha_{\mathrm{exc,common}}$ | $n_{\mathrm{surv}}(L/2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.000069 | 0.001542 | 0.001540 | 1.266 | **1.497** (0.8979) | 1.596 | 270 |
| 0.020 | 0.000278 | 0.001549 | 0.001524 | 1.255 | **1.632** (0.8810) | 1.027 | 268 |
| 0.050 | 0.000694 | 0.002085 | 0.001966 | 0.729 | **1.305** (0.9488) | 0.934 | 268 |
| 0.100 | 0.001389 | 0.004105 | 0.003863 | 0.559 | **1.150** (0.9926) | 1.182 | 268 |
| 0.200 | 0.002778 | 0.004954 | 0.004102 | 0.388 | **0.982** (0.9920) | 0.974 | 264 |
| 0.500 | 0.006944 | 0.008803 | 0.005410 | 0.104 | **0.748** (0.9698) | 1.291 | 256 |
| 1.000 | 0.013889 | 0.016036 | 0.008015 | 0.062 | **0.919** (0.9901) | 2.346 | 239 |

Across `orig_48_36_24` ($\alpha_{\mathrm{exc}} \in [0.059, 1.494]$, $\Delta y_{\mathrm{exc}}(L/2) \in [0.00010, 0.05115]$) and `fixed_48_36_24` ($\alpha_{\mathrm{exc}} \in [0.421, 1.502]$, $\Delta y_{\mathrm{exc}}(L/2) \in [0.00037, 0.03409]$) the same strong dependence occurs: discrete jumps happen when a pair straddles the current sheet $y=0$ (sending the two lines along opposite $B_x$ signs), and quadrature subtraction removes only uncorrelated $d_{\mathrm{init}}^2$.

**What IS independent of $d_{\mathrm{init}}$:**
- Across every tested separation in `recheck_diagnostics.json.gz`, $\Delta z_{\mathrm{rms}}(L/2) \le 1.69\times 10^{-5}$ (`48×36×24`) and $\le 4.53\times 10^{-8}$ (`96×72×8`), and in the archived 11 shards $\Delta z_{\mathrm{rms}}(L/2) \le 9.05\times 10^{-5}$.
- `by_zfluc_rms` at $y=0$ remains $< 5\times 10^{-5}$ on `48×36×24` (`v2`) and $8.22\times 10^{-13}$ on `96×72×8` (`v2`), and `psi_box_end` / `e_mag_end` change by $\le 0.051\%$ across `pert_noise ∈ {0, 0.005, 0.05}`.
- Neither Richardson superdiffusion ($\alpha = 1.5$) nor intrinsic linear/ballistic divergence ($\alpha \approx 1$) is established by these runs.

### 5.3 GLM Damping Telemetry and `48×36×8` Specificity (`data/recheck_diagnostics.json.gz`)

| Run | Solver | Grid | `cfl` | `diag` | `smax_max` | `ch_max` | `max dt·ch²/(0.18 h)` | `max dt·ch/(0.18 h)` | `divb_max` | `max |psi_GLM|` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `orig_48_36_24_d04` | `solve.cpp` | `48×36×24` | 0.30 | 0.40 | 1.6205 | **0.8103** | **0.6752** | 0.8333 | **0.17811** | 1.05062 |
| `orig_48_36_24` | `solve.cpp` | `48×36×24` | 0.30 | 0.25 | 1.6205 | **0.8103** | **0.6752** | 0.8333 | **0.19294** | 1.05600 |
| `fixed_48_36_24` | `solve_fixed.cpp` | `48×36×24` | 0.30 | 0.25 | 1.6229 | 0.8115 | 0.6762 | 0.8333 | **0.02070** | 0.00108 |
| `v2_48_36_24_d02` | `solve_fixed_v2.cpp` | `48×36×24` | 0.30 | 0.20 | 1.6211 | 0.8105 | 0.6755 | 0.8333 | **0.01837** | 0.00253 |
| `orig_48_36_24_cfl015` | `solve.cpp` | `48×36×24` | 0.15 | 0.25 | 1.6205 | 0.8102 | 0.3376 | 0.4167 | **0.01702** | 0.00331 |
| `orig_48_36_16` | `solve.cpp` | `48×36×16` | 0.30 | 0.25 | 1.6202 | 0.8101 | 0.6751 | 0.8333 | **0.01693** | 0.00328 |
| `orig_48_36_8` | `solve.cpp` | `48×36×8` | 0.30 | 0.25 | 1.6195 | **0.8098** | **0.6748** | 0.8333 | **0.01681** | 0.00322 |
| `fixed_48_36_8` | `solve_fixed.cpp` | `48×36×8` | 0.30 | 0.25 | 1.6217 | 0.8109 | 0.6757 | 0.8333 | **0.02067** | 0.00107 |
| `v2_48_36_8` | `solve_fixed_v2.cpp` | `48×36×8` | 0.30 | 0.25 | 1.6201 | 0.8100 | 0.6750 | 0.8333 | **0.01799** | 0.00250 |
| `v2_96_72_8` | `solve_fixed_v2.cpp` | `96×72×8` | 0.30 | 0.25 | 1.7189 | **0.8595** | **0.7162** | 0.8333 | **0.01394** | 0.00191 |

In every single run, $c_h = 0.5 s_{\max} \le 0.86 < 1$, so `solve.cpp`'s original damping rate $c_h^2/(0.18 h_{\min})$ is **smaller** than the intended $c_h/(0.18 h_{\min})$ and well inside the explicit SSP-RK2 stability limit (`2.0`). The large `8.61×` (`0.17811 → 0.02070`, `diag=0.40`) / `9.70×` (`0.17811 → 0.01837`, `diag=0.20`) `divb_max` reduction occurs **specifically** on the `48×36×24`, `cfl=0.30` control where $dz = dx = h_{\min}$ and `solve.cpp`'s under-damped coupled GLM wave grows transiently (`|psi_GLM| → 1.056`); reducing `cfl` to `0.15` (`0.01702`), coarsening $n_z$ to `16` (`0.01693`), or coarsening $n_z$ to `8` (`0.01681` vs. `0.02067` for `solve_fixed.cpp` and `0.01799` for `solve_fixed_v2.cpp`) eliminates that transient completely.

---

## 6. Literature Context

- **Ming & Russell (2026), arXiv:2611.09354** (*Existence of Distinct Strong and Weak Shear Regimes of Self-Generated Turbulent Magnetic Reconnection*, ApJL accepted): reports weak-shear/guide-field ($\sim 0.01\,V_A$) and strong-shear/antiparallel ($\sim 0.03\,V_A$) regimes at $S_L = 10^5$ without external forcing. Neither our archived shards (which lack X-line / upstream-$B_x$ diagnostics) nor our numerical-dissipation-dominated coarse reruns provide a valid rate to compare against $\sim 0.03\,V_A$.
- **Beg, Russell & Hornig (2022), arXiv:2209.04492** (*Evolution, structure and topology of self-generated turbulent reconnection layers*, ApJ 940, 94): finds outer stochastic thickness exceeding inner turbulent-EMF scale by $\sim 6\times$. Our archived runs yield $\delta_{\mathrm{stoch}}/\delta_{\mathrm{inner}} = 0.82\text{--}0.93 < 1$ because $(x,z)$-plane-mean subtraction conflates coherent 2D X-point structure with turbulence.
- **Beresnyak (2017), arXiv:1301.7424** (*Three-dimensional Spontaneous Magnetic Reconnection*, ApJ 834, 47): reports spontaneous 3D rate $\sim 0.015\,v_A$ and LV estimate $0.018\,C_{\mathrm{LV}}^3 v_{Ay}$ ($C_{\mathrm{LV}}=0.94$). Archived `implied_C_LV_ratio` values are **not** comparable to Beresnyak's $C_{\mathrm{LV}}$ and are withdrawn from physical interpretation.
- **Lazarian & Vishniac (1999), astro-ph/9811037**, **Kowal et al. (2009), arXiv:0903.2052**, and **Eyink et al. (2013), *Nature* 497, 466–469**: establish that turbulent fast reconnection relies on sustained 3D stochastic wandering and Richardson superdiffusion ($\Delta_{\mathrm{rms}} \propto s^{3/2}$). Our runs remain quasi-2.5D ($\Delta z_{\mathrm{rms}}(L/2) \le 9.05\times 10^{-5}$, `by_zfluc_rms < 5e-5`) and yield strongly $d_{\mathrm{init}}$-dependent $\alpha_{\mathrm{exc}}$ values, so they test neither Richardson superdiffusion nor an intrinsic $\alpha \approx 1$ scaling.

---

## 7. Next Steps Required to Resolve `PC-014255`

1. Replace the diffusive minmod/Rusanov solver with a higher-order constrained-transport Riemann solver (e.g., HLLD + CT with WENO/PPM) so that numerical dissipation falls far below resistive dissipation at $S_L = 10^5$ and $\delta_{\mathrm{SP}}$ is resolved.
2. Always record upstream $\Phi_x(x=0, t)$, X-line $E_z(0,0)$ (including numerical/FV flux contributions), open-$x$ outflow $E_z(\pm L_x/2, 0)$, and upstream $B_{x,\mathrm{up}} V_{A,\mathrm{up}}$ normalization rather than box-contained $|B_y|$ flux derivatives.
3. Replace zero-gradient $x$-outflow and conducting $y$-walls with boundaries preserving upstream $B_x$ and $V_A$, trigger 3D turbulence without disrupting the sheet, and measure field-line pair dispersion across multiple small $d_{\mathrm{init}} \ll \Delta y$ strictly excluding separatrix-straddling pairs and using a common surviving ensemble (or Lagrangian flux-bundle tracking).
