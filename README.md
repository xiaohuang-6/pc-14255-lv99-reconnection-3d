# PC-014255: 3D Turbulent Resistive-MHD LV99 Test and Solver Audit (Revision-2)

Partial, machine-verified contribution to Physics Commons problem **`PC-014255`** (*Testing a field-line-wandering reconnection rate at zero guide field*), updated for **revision-2** to add:

1. **A resolved, unforced, zero-guide-field ($B_g = 0$) 3D self-generated turbulent resistive-MHD DNS suite** (`data/turb_mhd_ps.cpp.gz`, `data/turb_mhd_rev2.json.gz`, 9 runs up to isotropic `160×160×160` at $S_L = 10^4$), reporting upstream flux-loss rate, measured exhaust widths, and field-line-dispersion width/rate predictions over the **exact same interval** $t \in [3.0, 7.0]$.
2. **A corrected explanation of the `48×36×24` `div B` transient** backed by isolated explicit-vs-exact-exponential $\psi_{\mathrm{GLM}}$ damping ablations (`data/diag_glm_rev2.cpp.gz`, `data/glm_damping_ablation_rev2.json.gz`).

> **Status: Partial Result (Open Question at $S_L = 10^5$ Remains Open; Revision-2).**
> The new incompressible pseudospectral DNS runs at $S_L \le 10^4$ (10× below Ming & Russell's $S_L = 10^5$) test field-line wandering against independently measured exhaust widths and upstream flux-loss rates in a genuinely 3D, resolved, zero-numerical-dissipation turbulent antiparallel layer. It does **not** claim to reproduce the compressible $S_L = 10^5$, $\sim 0.03\,V_A$ state of Ming & Russell (2026).

## Key Revision-2 Results

### 1. Resolved 3D Self-Generated Turbulent Antiparallel DNS (`turb_mhd_ps.cpp.gz`, `turb_mhd_rev2.json.gz`)

Dealiased (2/3 rule) 3D pseudospectral incompressible resistive–viscous MHD (`FFTW3` + OpenMP, integrating-factor SSP-RK2), periodic double Harris sheet with $B_g = 0$ ($\max|\langle B_z\rangle| = 0$), $\mathrm{Pm} = 1$, localized divergence-free multi-mode initial seed (`pert_v = 0.06`, `pert_b = 0.04` for $L_z = 1.0$), **zero external forcing for $t > 0$**. Across all 9 runs: $\max|\widehat{\nabla\cdot\mathbf{B}}| \le 1.20\times 10^{-15}$, energy-budget conservation error $\le 3.72\times 10^{-6}$ (**negligible numerical dissipation**), and Faraday closure $|v_{\mathrm{rec,flux}} - v_{\mathrm{rec,EMF}}|/|v_{\mathrm{rec,flux}}| \le 2.0\%$.

Flagship same-interval comparison ($t \in [3.0, 7.0]$, `n = 16` snapshots, normalized by $B_{\mathrm{up}} V_{A,\mathrm{up}} \approx 1.0$):

| Run | Grid | $S_L$ | 3D | $v_{\mathrm{rec,flux}}$ | $v_{\mathrm{rec,EMF}}$ | 3D EMF % | $E_{\mathrm{3D}}/E_{\mathrm{tot}}$ | $B_{z,\mathrm{rms}}$ | $\delta_{B_x,h}$ | $\delta_J$ | $\delta_{\mathrm{in}}$ | $\delta_{\mathrm{st}}$ | $\delta_{\mathrm{eff}}$ | $\delta_{\mathrm{LV99}}$ | $v_{\mathrm{LV99}}(V_A)$ | $v_{\mathrm{LV99}}(v_{\mathrm{out,95}})$ | $k_{\max}\eta_K$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`iso_160_s1e4_3d`** | `160³` | $10^4$ | 1 | **+0.00714** | +0.00700 | **85.3%** | **0.0815** | 0.0300 | 0.1553 | 0.1682 | 0.1270 | 0.1168 | **0.0250** | **0.0445** | 0.0445 | **0.0126** | **0.96** |
| `iso_128_s1e4_3d` | `128³` | $10^4$ | 1 | +0.00717 | +0.00703 | 85.1% | 0.0823 | 0.0318 | 0.1581 | 0.1729 | 0.1287 | 0.1079 | 0.0264 | 0.0487 | 0.0487 | 0.0131 | 0.75 |
| `iso_128_s1e4_3d_s2` | `128³` | $10^4$ | 1 | +0.00545 | +0.00538 | 79.3% | 0.0602 | 0.0259 | 0.1521 | 0.1521 | 0.1172 | 0.0862 | 0.0193 | 0.0399 | 0.0399 | 0.0112 | 0.77 |
| `iso_128_s5e3_3d` | `128³` | $5\times 10^3$ | 1 | +0.00578 | +0.00571 | 62.1% | 0.0354 | 0.0265 | 0.1570 | 0.1550 | 0.1028 | 0.0796 | 0.0299 | 0.0388 | 0.0388 | 0.0074 | **1.24** |
| `iso_128_s1e4_2d` | `128²×32` | $10^4$ | 0 | +0.00424 | +0.00419 | 0.0% | 0.0000 | 0.0024 | 0.1953 | 0.1536 | 0.1602 | 0.4919 | 0.0383 | 0.2150 | 0.2150 | 0.0203 | 0.18 |

- **Sustained 3D turbulence & resolution:** In `iso_160_s1e4_3d`, $E_{\mathrm{kin}}$ grows **6.27×** (`0.000549 → 0.003439`), `99.4%` of fluctuation energy (`8.15%` of total energy) sits in $k_z \neq 0$ modes, `7.6%` of $k_z\neq 0$ energy cascades into unseeded $m_z \ge 7$ modes, $\delta_{\mathrm{SP}}/\Delta y = 1.60$ ($\delta_J/\Delta y \approx 27$), $k_{\max}\eta_K = 0.96\text{--}1.03$, and `128³` vs `160³` agree to **0.4%** in $v_{\mathrm{rec,flux}}$ and **0.2%** in $v_{\mathrm{emf,3d}}$.
- **LV99 comparison:** Nominal $v_{\mathrm{LV99}}(V_A) = \delta_{\mathrm{LV99}}/L_x = 0.0445$ (`2048` single field lines over $L_x/2$, 100% periodic survival) **overpredicts** $v_{\mathrm{rec,flux}} = 0.00714$ by **6.24×** (`6.24×–7.32×` across isotropic 3D runs). Using measured $v_{\mathrm{out,95}} = 0.284\,V_A$ gives $v_{\mathrm{LV99}}(v_{\mathrm{out,95}}) = 0.0126$ (**1.77×** above $v_{\mathrm{rec,flux}}$; equivalently $\delta_{\mathrm{LV99}}/\delta_{\mathrm{eff}} = 1.78\times$, range `1.29×–2.06×`). Macroscopic layer widths ($\delta_{B_x,h}=0.155$, $\delta_J=0.168$, $\delta_{\mathrm{in}}=0.127$, $\delta_{\mathrm{st}}=0.117$) are **2.6×–3.8× wider** than $\delta_{\mathrm{LV99}} = 0.0445$. Orthogonal `z`-pair dispersion shows superlinear slopes $\alpha_{\mathrm{zp}} = 1.26\text{--}1.57$ ($d_{\mathrm{init}} \le 0.25\Delta y$, $t=6.50$) with remaining $d_{\mathrm{init}}$ dependence (narrow $S_L=10^4$ inertial range).

### 2. Corrected `48×36×24` `div B` Transient Explanation (`diag_glm_rev2.cpp.gz`, `glm_damping_ablation_rev2.json.gz`)

The revision-1 explanation treated the damping term in isolation and attributed the transient to damping that is "too weak." Changing **only** the $\psi_{\mathrm{GLM}}$ damping rate and integration method on `48×36×24` ($S_L = 10^4$, `Pm = 1`, `cfl = 0.30`, `seed = 42`) proves otherwise:

- Original weak rate $c_h^2/(0.18 h_{\min})$ applied **explicitly**: `divb_max = 0.145135` (`t <= 3`), `0.192939` (`t <= 8`).
- Same weak rate applied as an **exact exponential** (Strang split): **`0.016974`** (`t <= 3`), **`0.016974`** (`t <= 8`, unchanged).
- Same weak rate applied as an **exact exponential** (per RK2 stage): `0.018948` (`t <= 3` and `t <= 8`).
- Intended stronger rate $c_h/(0.18 h_{\min})$ applied **explicitly**: **`0.693731`** (`t <= 3`), `0.886198` (`t <= 8`).
- Intended stronger rate applied as an **exact exponential** (Strang split): `0.017922` (`t <= 3`), `0.018023` (`t <= 8`).

The transient therefore comes from the **explicit treatment of the damping term together with the rest of the coupled update at this time step**, not from the missing factor of $c_h$.

### 3. Retained Revision-1 Solver Audit & Diagnostics

All revision-1 artifacts and verified findings remain intact: box-contained $|B_y|$ flux derivatives relabeled `dpsi_box_dt_*` (no comparison to `0.03 V_A`), upstream `-dPhi_x0/dt` numerical-dissipation diagnosis on the coarse compressible Rusanov grids, withdrawal of the intrinsic `alpha_exc ≈ 1` claim via multi-separation sweeps (`0.005–2.0 dy`), `48×36×8` control specificity (`0.01681` orig vs `0.02067` fixed vs `0.01799` v2), Ohm's-law resistive sign fix in `solve_fixed_v2.cpp`, and 7 primary + 4 segregated legacy-unpatched production shards.

## Reproduction

Pure Python 3 standard library only (zero external dependencies):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verified byte-identical across two consecutive runs with **22 manifest artifacts (341,207 bytes)** and **20/20 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `de85e8c89c3b95e88037f6c9e969b670ef4b4e55b415daa584e3f7aaeb88b618`

## Repository Contents

- `proof.md` — governing equations, bug audit (B1–B9), shard tables, revision-1 flux/dispersion/GLM analyses, revision-2 GLM ablation and 3D turbulent DNS comparison, literature context, and remaining scope gap
- `verify.py` / `verify.sh` — pure-stdlib verifier + 20/20 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `summary.json` — machine-readable revision-2 summary
- `manifest.json` — top-level SHA-256 manifest of repository files
- `log.md` — verification, bug-audit, and revision-1/2 update log
- `data/` — losslessly compressed (`gzip -9 -n`) problem metadata, compressible solver versions (`solve*.cpp.gz`, `diag_recheck.cpp.gz`, `diag_glm_rev2.cpp.gz`), 3D pseudospectral DNS solver (`turb_mhd_ps.cpp.gz`), 7 primary + 4 segregated legacy shards, `local_checks.json.gz`, `recheck_diagnostics.json.gz`, `glm_damping_ablation_rev2.json.gz`, `turb_mhd_rev2.json.gz`, and `data/manifest.json`
