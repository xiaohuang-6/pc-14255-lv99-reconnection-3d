#!/usr/bin/env python3
"""Pure-stdlib verifier and fail-closed tamper suite for PC-014255 (revision-1)."""

import copy
import gzip
import hashlib
import json
import math
import os

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")


def is_finite_tree(obj):
    if isinstance(obj, bool):
        return True
    if isinstance(obj, (int, str)) or obj is None:
        return True
    if isinstance(obj, float):
        return math.isfinite(obj)
    if isinstance(obj, dict):
        return all(isinstance(k, str) and is_finite_tree(v) for k, v in obj.items())
    if isinstance(obj, list):
        return all(is_finite_tree(v) for v in obj)
    return False


def ols_loglog_slope(xs, ys):
    assert len(xs) == len(ys) and len(xs) >= 2, "insufficient points for OLS fit"
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    assert sxx > 0.0, "degenerate x variance in OLS fit"
    slope = sxy / sxx
    r2 = (sxy * sxy) / (sxx * syy) if syy > 0.0 else 0.0
    return slope, r2


def load_gz_bytes(rel_path):
    full = os.path.join(DATA_DIR, rel_path)
    with open(full, "rb") as f:
        return f.read()


def verify_manifest(manifest, blob_map):
    assert manifest.get("schema") == "pc-data-manifest-v1", "unexpected manifest schema"
    assert manifest.get("problem_id") == "PC-014255", "unexpected problem_id"
    primary = manifest.get("primary_shards", [])
    legacy = manifest.get("legacy_unpatched_shards", [])
    assert len(primary) == 7, f"expected 7 primary shards, got {len(primary)}"
    assert len(legacy) == 4, f"expected 4 legacy shards, got {len(legacy)}"
    assert set(primary).isdisjoint(set(legacy)), "primary and legacy shards overlap"
    for p in primary:
        assert "legacy_unpatched" not in p, f"legacy shard leaked into primary_shards: {p}"
    for p in legacy:
        assert p.startswith("legacy_unpatched/"), f"legacy shard not segregated: {p}"
    assert manifest.get("recheck_diagnostics") == "recheck_diagnostics.json.gz"
    assert manifest.get("recheck_driver") == "diag_recheck.cpp.gz"

    arts = manifest.get("artifacts", {})
    assert set(arts.keys()) == set(blob_map.keys()), "manifest artifact set mismatch"
    for rel, meta in sorted(arts.items()):
        raw = blob_map[rel]
        assert len(raw) == meta["bytes"], f"byte size mismatch for {rel}"
        digest = hashlib.sha256(raw).hexdigest()
        assert digest == meta["sha256"], f"sha256 mismatch for {rel}"


def verify_shard(doc, is_legacy):
    assert is_finite_tree(doc), "non-finite value detected in shard"
    assert doc["problem"] == "PC-014255", "wrong problem id"
    p = doc["params"]
    s = doc["summary"]
    rt = doc["runtime"]
    fl = doc["field_line_dispersion"]
    ts = doc["time_series"]

    assert p["guide_field_Bg"] == 0.0, "guide field must be zero"
    assert p["lx"] == 1.0 and p["ly"] == 1.0 and p["lz"] == 0.5, "unexpected domain"
    assert p["cs"] == 1.0 and p["delta0"] == 0.04 and p["pert_noise"] == 0.005, "unexpected plasma params"
    assert p["tmax"] == 8.0 and p["n_fieldline_pairs"] == 4096, "incomplete horizon or pair count"
    assert rt["total_steps"] > 0 and rt["omp_threads"] == 128, "unexpected runtime metadata"

    assert len(ts) == 41, f"expected 41 snapshots, got {len(ts)}"
    assert abs(ts[0]["t"]) < 1e-12 and abs(ts[-1]["t"] - 8.0) < 1e-9, "bad time bounds"
    for i in range(1, len(ts)):
        assert ts[i]["t"] > ts[i - 1]["t"], "time series not strictly increasing"
        # Archived `vrec_psi` is d(Psi_box)/dt for |By| flux still inside the box (NOT X-line rate).
        fd = (ts[i]["psi"] - ts[i - 1]["psi"]) / (ts[i]["t"] - ts[i - 1]["t"])
        assert abs(ts[i]["vrec_psi"] - fd) < 1e-6, f"box |By| flux FD mismatch at idx={i}"

    # Divergence bound (primary patched vs legacy unpatched)
    divb_max = max(r["divb_err"] for r in ts)
    assert all(r["divb_err"] >= 0.0 for r in ts), "negative divb_err"
    divb_cap = 0.010 if is_legacy else 0.012
    assert divb_max <= divb_cap, f"divb_max={divb_max} exceeds cap={divb_cap}"

    # Late window averages (t >= 0.6 * tmax) — archived field consistency checks
    t_cut = 0.6 * p["tmax"]
    ss_rows = [r for r in ts if r["t"] >= t_cut]
    assert len(ss_rows) >= 16, "late window too short"
    ss_dpsi = sum(r["vrec_psi"] for r in ss_rows) / len(ss_rows)
    ss_vin = sum(r["vin"] for r in ss_rows) / len(ss_rows)
    ss_din = sum(r["delta_inner"] for r in ss_rows) / len(ss_rows)
    ss_dst = sum(r["delta_stoch"] for r in ss_rows) / len(ss_rows)
    assert abs(s["steady_vrec_psi_over_va"] - ss_dpsi) < 1e-6, "steady_vrec_psi mismatch"
    assert abs(s["steady_vin_over_va"] - ss_vin) < 1e-6, "steady_vin mismatch"
    assert abs(s["steady_delta_inner_over_L"] - ss_din) < 1e-6, "steady_delta_inner mismatch"
    assert abs(s["steady_delta_stoch_over_L"] - ss_dst) < 1e-6, "steady_delta_stoch mismatch"

    # Field-line dispersion archived arithmetic checks (single fixed d_init = 0.5 dy)
    sv, dy, dz = fl["s"], fl["dy_rms"], fl["dz_rms"]
    assert len(sv) == 81 and len(dy) == 81 and len(dz) == 81, "expected 81 arc-length samples"
    assert abs(sv[0]) < 1e-12 and abs(sv[-1] - 0.5) < 1e-12, "bad arc-length range"
    d0_exp = 0.5 * (p["ly"] / p["ny"])
    assert abs(dy[0] - d0_exp) < 1e-6, f"initial pair offset dy[0]={dy[0]} != {d0_exp}"
    assert abs(s["lv99_delta_y_half_L"] - dy[-1]) < 1e-7, "lv99_delta_y_half_L mismatch"
    assert abs(s["lv99_delta_z_half_L"] - dz[-1]) < 1e-8, "lv99_delta_z_half_L mismatch"
    # Legacy JSON arithmetic consistency only (not used as a physical reconnection-rate comparison).
    assert abs(s["lv99_predicted_vrec_over_va"] - dy[-1] / p["lx"]) < 1e-7, "archived dy_half/L mismatch"
    c_lv_exp = s["steady_vrec_psi_over_va"] / s["lv99_predicted_vrec_over_va"]
    assert abs(s["implied_C_LV_ratio"] - c_lv_exp) < 1e-6, "archived ratio mismatch"

    # Exact OLS slope recomputation on archived indices [16, 64] (d_init = 0.5 dy only).
    # Note: alpha_exc is NOT claimed to be an intrinsic ballistic exponent (see recheck_diagnostics).
    ns = len(sv) - 1
    i_lo, i_hi = max(2, ns // 5), (4 * ns) // 5
    a_raw, r2_raw = ols_loglog_slope(
        [math.log(sv[i]) for i in range(i_lo, i_hi + 1)],
        [math.log(dy[i]) for i in range(i_lo, i_hi + 1)],
    )
    assert abs(s["lv99_richardson_alpha"] - a_raw) < 1e-5, "richardson_alpha mismatch"

    dy_exc = [math.sqrt(max(0.0, y * y - dy[0] * dy[0])) for y in dy]
    a_exc, r2_exc = ols_loglog_slope(
        [math.log(sv[i]) for i in range(i_lo, i_hi + 1)],
        [math.log(dy_exc[i]) for i in range(i_lo, i_hi + 1)],
    )
    assert r2_exc >= 0.97, f"poor excess log-log fit R2={r2_exc}"
    assert 0.80 <= a_exc <= 1.05, f"unexpected archived alpha_exc={a_exc}"

    # Fit-window sensitivity check on archived d_init = 0.5 dy curves
    a_exc_early, _ = ols_loglog_slope(
        [math.log(sv[i]) for i in range(4, 17)],
        [math.log(dy_exc[i]) for i in range(4, 17)],
    )
    a_exc_late, _ = ols_loglog_slope(
        [math.log(sv[i]) for i in range(40, 81)],
        [math.log(dy_exc[i]) for i in range(40, 81)],
    )

    # Quasi-2.5D / non-turbulent & magnetic-energy retention diagnostics
    assert dz[-1] <= 1.0e-4, f"unexpectedly large z-wandering dz={dz[-1]}"
    assert ss_dst < ss_din, "expected delta_stoch < delta_inner in this quasi-2.5D state"
    em_ratio = ts[-1]["e_mag"] / ts[0]["e_mag"]
    assert 0.35 <= em_ratio <= 0.45, f"unexpected e_mag retention ratio={em_ratio}"
    # Ohm's-law sign bug present in archived solve.cpp / solve_fixed.cpp (ez_res > 0 while ez_lam, ez_turb < 0)
    last = ts[-1]
    assert last["ez_lam"] < 0.0 and last["ez_turb"] < 0.0 and last["ez_res"] > 0.0, "unexpected final ez signs"

    # Box |By| flux post-minimum rise (still NOT X-line reconnection rate due to open x boundaries)
    psi_min_row = min(ts, key=lambda r: r["psi"])
    rising = [r for r in ts if r["t"] > psi_min_row["t"] + 1e-9]
    assert len(rising) >= 5, "missing rising box-|By| phase"
    dpsi_rise_net = (ts[-1]["psi"] - psi_min_row["psi"]) / (ts[-1]["t"] - psi_min_row["t"])
    dpsi_end3 = sum(r["vrec_psi"] for r in ts[-3:]) / 3.0

    return {
        "task_id": doc["task_id"],
        "seed": doc["seed"],
        "grid": f"{p['nx']}x{p['ny']}x{p['nz']}",
        "SL": p["lundquist_SL"],
        "Pm": p["prandtl_Pm"],
        "steps": rt["total_steps"],
        "psi_t0": ts[0]["psi"],
        "psi_min": psi_min_row["psi"],
        "t_psi_min": psi_min_row["t"],
        "psi_end": ts[-1]["psi"],
        "dpsi_ss": s["steady_vrec_psi_over_va"],
        "dpsi_rise_net": dpsi_rise_net,
        "dpsi_end3": dpsi_end3,
        "dy_raw_over_L": dy[-1] / p["lx"],
        "dy_exc_over_L": dy_exc[-1] / p["lx"],
        "alpha_raw": a_raw,
        "r2_raw": r2_raw,
        "alpha_exc": a_exc,
        "r2_exc": r2_exc,
        "alpha_exc_early": a_exc_early,
        "alpha_exc_late": a_exc_late,
        "dz_half": dz[-1],
        "d_in": ss_din,
        "d_st": ss_dst,
        "em_ratio": em_ratio,
        "divb_max": divb_max,
        "ez_res_corr_end": -last["ez_res"],
        "ez_sum_corr_end": last["ez_lam"] + last["ez_turb"] - last["ez_res"],
    }


def verify_local_checks(bundle):
    assert is_finite_tree(bundle), "non-finite value in local_checks"
    assert bundle["schema"] == "pc-14255-local-checks-v1", "wrong local_checks schema"
    assert bundle["grid"] == [48, 36, 24], "unexpected local_checks grid"
    runs = bundle["runs"]
    required = ["orig_n005", "fixed_n005", "v2_n005", "v2_n0", "v2_n05", "v2_cfl015"]
    for k in required:
        assert k in runs, f"missing local check {k}"

    orig = runs["orig_n005"]
    fix = runs["fixed_n005"]
    v2 = runs["v2_n005"]
    v2_0 = runs["v2_n0"]
    v2_05 = runs["v2_n05"]
    v2_cfl = runs["v2_cfl015"]

    # Control-specific (48x36x24, cfl=0.30, diag=0.40/0.20) divB reduction checks
    assert orig["divb_max"] / fix["divb_max"] > 8.0, "expected >8x divb reduction on 48x36x24 control"
    assert orig["divb_max"] / v2["divb_max"] > 9.0, "expected >9x divb reduction on 48x36x24 control"
    assert v2["divb_max"] < fix["divb_max"], "expected v2 < fixed divb_max on 48x36x24 control"

    # Ohm's-law sign fix check
    assert orig["ez_res_end"] > 0.0 and fix["ez_res_end"] > 0.0, "expected legacy ez_res sign bug in orig/fixed"
    assert v2["ez_res_end"] < 0.0 and v2["ez_lam_end"] < 0.0 and v2["ez_turb_end"] < 0.0, (
        "v2 Ohm's law electric field terms must share negative sign"
    )

    # Laminar insensitivity check (noise = 0 vs 0.005 vs 0.05)
    for other in (v2_0, v2_05):
        rel_psi = abs(other["psi_end"] - v2["psi_end"]) / v2["psi_end"]
        assert rel_psi < 0.001, f"noise sensitivity unexpectedly large: rel_psi={rel_psi}"
        rel_em = abs(other["e_mag_end"] - v2["e_mag_end"]) / v2["e_mag_end"]
        assert rel_em < 0.001, f"noise energy sensitivity unexpectedly large: rel_em={rel_em}"

    # Verify previously unmentioned v2 alpha_exc (~1.27 at d_init = 0.5 dy)
    v2_alphas = [r["summary"]["lv99_richardson_alpha_excess"] for r in (v2, v2_0, v2_05, v2_cfl)]
    assert all(1.26 <= a <= 1.29 for a in v2_alphas), f"unexpected v2 alpha_exc values: {v2_alphas}"

    # Time-step convergence check (cfl=0.15 vs 0.30)
    assert abs(v2_cfl["psi_end"] - v2["psi_end"]) / v2["psi_end"] < 0.01, "CFL psi_end mismatch"
    assert abs(v2_cfl["e_mag_end"] - v2["e_mag_end"]) / v2["e_mag_end"] < 0.01, "CFL e_mag_end mismatch"

    # Open-boundary flux loss & LV99 survivorship bias checks
    assert v2["bx_up_end"] / v2["bx_up_t0"] < 0.35, "expected strong upstream Bx drop at 48x36x24"
    assert v2["n_surv_half_L"] / v2["n_surv_t0"] < 0.45, "expected <45% LV99 pair survival at s=L/2"
    assert v2["by_zfluc_rms_end"] < 1.0e-4, "expected tiny z-fluctuations in quasi-2.5D state"

    return {
        "divb_ratio_orig_to_fixed_48_36_24": orig["divb_max"] / fix["divb_max"],
        "divb_ratio_orig_to_v2_48_36_24": orig["divb_max"] / v2["divb_max"],
        "v2_alpha_exc_min": min(v2_alphas),
        "v2_alpha_exc_max": max(v2_alphas),
        "noise_rel_psi_0_to_05": abs(v2_05["psi_end"] - v2_0["psi_end"]) / v2_0["psi_end"],
        "cfl_rel_psi": abs(v2_cfl["psi_end"] - v2["psi_end"]) / v2["psi_end"],
        "bx_up_retention_48": v2["bx_up_end"] / v2["bx_up_t0"],
        "n_surv_frac_48": v2["n_surv_half_L"] / v2["n_surv_t0"],
    }


def verify_recheck_diagnostics(bundle):
    assert is_finite_tree(bundle), "non-finite value in recheck_diagnostics"
    assert bundle["schema"] == "pc-14255-recheck-diagnostics-v1", "wrong recheck schema"
    assert bundle["problem_id"] == "PC-014255"
    runs = bundle["runs"]
    required = [
        "orig_48_36_24",
        "orig_48_36_24_d04",
        "fixed_48_36_24",
        "v2_48_36_24",
        "v2_48_36_24_d02",
        "orig_48_36_24_cfl015",
        "orig_48_36_16",
        "orig_48_36_8",
        "fixed_48_36_8",
        "v2_48_36_8",
        "v2_96_72_8",
    ]
    for k in required:
        assert k in runs, f"missing recheck run {k}"

    for key, r in runs.items():
        gs = r["glm_stats"]
        # Reviewer point 3: c_h = 0.5 s_max < 1 across all verified controls,
        # so original c_h^2/(0.18 h) < intended c_h/(0.18 h) and stays below SSP-RK2 limit 2.0.
        assert 0.0 < gs["ch_max"] < 1.0, f"{key}: ch_max={gs['ch_max']} not < 1"
        assert 0.0 < gs["dt_damp_orig_max"] < gs["dt_damp_intended_max"] < 2.0, (
            f"{key}: invalid damping rate ordering"
        )
        ts = r["time_series"]
        assert abs(max(h["divb_err"] for h in ts) - gs["divb_max"]) < 1e-6, f"{key}: divb_max mismatch"
        assert abs(max(h["psi_glm_max"] for h in ts) - gs["psi_glm_max"]) < 1e-6, f"{key}: psi_glm_max mismatch"
        for i in range(1, len(ts)):
            dt = ts[i]["t"] - ts[i - 1]["t"]
            assert dt > 0.0
            fd_x0 = -(ts[i]["phi_x0_avg"] - ts[i - 1]["phi_x0_avg"]) / dt
            fd_box = (ts[i]["psi_box_abs"] - ts[i - 1]["psi_box_abs"]) / dt
            fd_ys = (ts[i]["phi_y0_signed_pos"] - ts[i - 1]["phi_y0_signed_pos"]) / dt
            assert abs(ts[i]["vrec_phi_x0"] - fd_x0) < 1e-5, f"{key}: vrec_phi_x0 FD mismatch at idx={i}"
            assert abs(ts[i]["vrec_psi_box"] - fd_box) < 1e-5, f"{key}: vrec_psi_box FD mismatch at idx={i}"
            assert abs(ts[i]["vrec_phi_y0_signed"] - fd_ys) < 1e-5, f"{key}: vrec_phi_y0_signed FD mismatch at idx={i}"

        # Window averages
        ss = [h for h in ts if h["t"] >= 4.8]
        w = r["flux_budget"]["window_t_ge_4p8"]
        assert w["n_samples"] == len(ss)
        avg_x0 = sum(h["vrec_phi_x0"] for h in ss) / len(ss)
        avg_ezx = -sum(h["ez_tot_xline"] for h in ss) / len(ss)
        avg_ezr = -sum(h["ez_res_xline"] for h in ss) / len(ss)
        avg_ezy = sum(h["ez_ywall_pos"] for h in ss) / len(ss)
        avg_box = sum(h["vrec_psi_box"] for h in ss) / len(ss)
        assert abs(w["vrec_phi_x0"] - avg_x0) < 1e-6, f"{key}: window vrec_phi_x0 mismatch"
        assert abs(w["neg_ez_tot_xline"] - avg_ezx) < 1e-6, f"{key}: window neg_ez_tot_xline mismatch"
        assert abs(w["neg_ez_res_xline"] - avg_ezr) < 1e-6, f"{key}: window neg_ez_res_xline mismatch"
        assert abs(w["dpsi_box_dt"] - avg_box) < 1e-6, f"{key}: window dpsi_box_dt mismatch"
        assert abs(w["inferred_ez_num_xline"] - (avg_x0 - avg_ezx - avg_ezy)) < 1e-6, f"{key}: num diss mismatch"

        # Multi-separation arithmetic consistency
        for row in r["multi_sep"]:
            assert abs(row["d_init"] - row["frac_dy"] * r["dy"]) < 1e-7, f"{key}: d_init mismatch"
            exc_exp = math.sqrt(max(0.0, row["dy_rms_half"] ** 2 - row["d_init"] ** 2))
            assert abs(row["dy_exc_half"] - exc_exp) < 1e-6, f"{key}: dy_exc_half mismatch"
        assert r["dz_rms_half_max_over_seps"] < 1.0e-4, f"{key}: dz_rms unexpectedly large"

    # Control-specific exact checks reproducing reviewer numbers
    o24_d04 = runs["orig_48_36_24_d04"]["glm_stats"]["divb_max"]
    f24 = runs["fixed_48_36_24"]["glm_stats"]["divb_max"]
    v24_d02 = runs["v2_48_36_24_d02"]["glm_stats"]["divb_max"]
    assert abs(o24_d04 - 0.17811134) < 1e-6, "orig 48x36x24 d04 mismatch"
    assert abs(f24 - 0.020697293) < 1e-6, "fixed 48x36x24 mismatch"
    assert abs(v24_d02 - 0.018369527) < 1e-6, "v2 48x36x24 d02 mismatch"

    o8 = runs["orig_48_36_8"]["glm_stats"]["divb_max"]
    f8 = runs["fixed_48_36_8"]["glm_stats"]["divb_max"]
    v8 = runs["v2_48_36_8"]["glm_stats"]["divb_max"]
    assert abs(o8 - 0.016814052) < 1e-5, f"orig 48x36x8 divb_max={o8}"
    assert abs(f8 - 0.020670921) < 1e-5, f"fixed 48x36x8 divb_max={f8}"
    assert o8 < f8, "expected orig < fixed on 48x36x8"
    assert runs["orig_48_36_24_cfl015"]["glm_stats"]["divb_max"] < 0.02
    assert runs["orig_48_36_16"]["glm_stats"]["divb_max"] < 0.02

    # Multi-separation dependence checks (proves alpha_exc and dy_exc are d_init-dependent)
    for key in ("orig_48_36_24", "fixed_48_36_24", "v2_48_36_24", "v2_96_72_8"):
        ms = runs[key]["multi_sep"]
        assert min(r["frac_dy"] for r in ms) <= 0.01, f"{key}: missing small d_init << 0.5 dy"
        alphas = [r["alpha_exc"] for r in ms]
        assert max(alphas) - min(alphas) > 0.8, f"{key}: expected strong alpha_exc spread across d_init"

    # Grid refinement reduces upstream Bx flux loss rate (numerical dissipation dominant on coarse grids)
    v_x0_48 = runs["v2_48_36_8"]["flux_budget"]["window_t_ge_4p8"]["vrec_phi_x0"]
    v_x0_96 = runs["v2_96_72_8"]["flux_budget"]["window_t_ge_4p8"]["vrec_phi_x0"]
    assert v_x0_96 < 0.7 * v_x0_48, "expected numerical dissipation in -dPhi_x0/dt to decrease on 96x72x8"

    return {
        "orig_48_36_8_divb": o8,
        "fixed_48_36_8_divb": f8,
        "v2_48_36_8_divb": v8,
        "orig_48_36_24_divb_d025": runs["orig_48_36_24"]["glm_stats"]["divb_max"],
        "orig_48_36_24_cfl015_divb": runs["orig_48_36_24_cfl015"]["glm_stats"]["divb_max"],
        "orig_48_36_16_divb": runs["orig_48_36_16"]["glm_stats"]["divb_max"],
        "v2_48_36_24_alpha_span": (
            min(r["alpha_exc"] for r in runs["v2_48_36_24"]["multi_sep"]),
            max(r["alpha_exc"] for r in runs["v2_48_36_24"]["multi_sep"]),
        ),
        "v2_96_72_8_alpha_span": (
            min(r["alpha_exc"] for r in runs["v2_96_72_8"]["multi_sep"]),
            max(r["alpha_exc"] for r in runs["v2_96_72_8"]["multi_sep"]),
        ),
        "v_x0_48_ss": v_x0_48,
        "v_x0_96_ss": v_x0_96,
    }


def verify_sources(src_orig, src_fixed, src_v2, src_diag):
    assert "const double cp2_inv = 1.0 / (0.18 * hmin * 1.0);" in src_orig
    assert "du[7] -= psi_damp * g.u[c + 7];" in src_orig
    assert "d.ez_res = -eta * jz_mean_y[jm];" in src_orig

    assert "const double psi_decay = std::exp(-dt * ch / (cr_glm * hmin));" in src_fixed
    assert "if (!std::isfinite(fx) || !std::isfinite(fy) || !std::isfinite(fz))" in src_fixed
    assert "d.ez_res = -eta * jz_mean_y[jm];" in src_fixed
    assert "g1.u[cell * NVAR + 7] *= psi_decay;" in src_fixed
    assert "g.u[cell * NVAR + 7] *= psi_decay;" in src_fixed

    assert "const double psi_half = std::exp(-0.5 * dt * ch / (cr_glm * hmin));" in src_v2
    assert "d.ez_res = eta * 0.5 * (jz_mean_y[jm - 1] + jz_mean_y[jm]);" in src_v2
    assert "dy_rms_excess" in src_v2 and "n_surv" in src_v2 and "bx_up_mean" in src_v2 and "by_zfluc_rms" in src_v2

    assert "vrec_phi_x0" in src_diag and "measure_multi_sep" in src_diag and "dt_damp_orig_max" in src_diag


def expect_fail(name, fn):
    try:
        fn()
    except AssertionError:
        return name
    raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {name}")


def main():
    with open(os.path.join(DATA_DIR, "manifest.json"), "r", encoding="utf-8") as f:
        manifest = json.load(f)

    blob_map = {}
    for rel in sorted(manifest["artifacts"].keys()):
        blob_map[rel] = load_gz_bytes(rel)

    verify_manifest(manifest, blob_map)

    problem = json.loads(gzip.decompress(blob_map["problem.json.gz"]).decode("utf-8"))
    assert problem["id"] == "PC-014255" and problem["status"] == "open"

    src_orig = gzip.decompress(blob_map["solve.cpp.gz"]).decode("utf-8")
    src_fixed = gzip.decompress(blob_map["solve_fixed.cpp.gz"]).decode("utf-8")
    src_v2 = gzip.decompress(blob_map["solve_fixed_v2.cpp.gz"]).decode("utf-8")
    src_diag = gzip.decompress(blob_map[manifest["recheck_driver"]]).decode("utf-8")
    verify_sources(src_orig, src_fixed, src_v2, src_diag)

    primary_docs = []
    primary_rows = []
    seen_tids = set()
    seen_seeds = set()
    for rel in manifest["primary_shards"]:
        doc = json.loads(gzip.decompress(blob_map[rel]).decode("utf-8"))
        row = verify_shard(doc, is_legacy=False)
        assert row["task_id"] not in seen_tids and row["seed"] not in seen_seeds
        seen_tids.add(row["task_id"])
        seen_seeds.add(row["seed"])
        primary_docs.append(doc)
        primary_rows.append(row)

    legacy_rows = []
    for rel in manifest["legacy_unpatched_shards"]:
        doc = json.loads(gzip.decompress(blob_map[rel]).decode("utf-8"))
        row = verify_shard(doc, is_legacy=True)
        assert row["task_id"] not in seen_tids and row["seed"] not in seen_seeds
        seen_tids.add(row["task_id"])
        seen_seeds.add(row["seed"])
        legacy_rows.append(row)

    local_bundle = json.loads(gzip.decompress(blob_map[manifest["local_checks"]]).decode("utf-8"))
    local_metrics = verify_local_checks(local_bundle)

    recheck_bundle = json.loads(gzip.decompress(blob_map[manifest["recheck_diagnostics"]]).decode("utf-8"))
    rc_metrics = verify_recheck_diagnostics(recheck_bundle)

    # 15 fail-closed tamper tests perturbing real observables / manifests / invariants
    base_doc = primary_docs[0]
    tamper_names = []

    def t1():
        m = copy.deepcopy(manifest)
        k = m["primary_shards"][0]
        m["artifacts"][k]["sha256"] = "0" * 64
        verify_manifest(m, blob_map)
    tamper_names.append(expect_fail("manifest_sha256_mismatch", t1))

    def t2():
        d = copy.deepcopy(base_doc)
        d["time_series"][-1]["divb_err"] = float("nan")
        verify_shard(d, False)
    tamper_names.append(expect_fail("nan_divb_err", t2))

    def t3():
        d = copy.deepcopy(base_doc)
        d["time_series"][10]["divb_err"] = 0.05
        verify_shard(d, False)
    tamper_names.append(expect_fail("divb_bound_exceeded", t3))

    def t4():
        d = copy.deepcopy(base_doc)
        d["time_series"][-1]["vrec_psi"] += 1.0e-3
        verify_shard(d, False)
    tamper_names.append(expect_fail("box_by_flux_fd_mismatch", t4))

    def t5():
        d = copy.deepcopy(base_doc)
        d["summary"]["steady_vrec_psi_over_va"] += 1.0e-3
        verify_shard(d, False)
    tamper_names.append(expect_fail("late_window_avg_mismatch", t5))

    def t6():
        d = copy.deepcopy(base_doc)
        d["summary"]["lv99_predicted_vrec_over_va"] *= 1.1
        verify_shard(d, False)
    tamper_names.append(expect_fail("archived_dy_half_over_L_mismatch", t6))

    def t7():
        d = copy.deepcopy(base_doc)
        d["summary"]["implied_C_LV_ratio"] += 0.05
        verify_shard(d, False)
    tamper_names.append(expect_fail("archived_ratio_field_mismatch", t7))

    def t8():
        d = copy.deepcopy(base_doc)
        d["field_line_dispersion"]["dy_rms"][64] *= 1.25
        verify_shard(d, False)
    tamper_names.append(expect_fail("richardson_alpha_ols_mismatch", t8))

    def t9():
        d = copy.deepcopy(base_doc)
        d["field_line_dispersion"]["dy_rms"][0] *= 1.5
        verify_shard(d, False)
    tamper_names.append(expect_fail("lv99_d_init_mismatch", t9))

    def t10():
        b = copy.deepcopy(local_bundle)
        b["runs"]["v2_n005"]["ez_res_end"] = -b["runs"]["v2_n005"]["ez_res_end"]
        verify_local_checks(b)
    tamper_names.append(expect_fail("v2_ez_res_sign_regression", t10))

    def t11():
        m = copy.deepcopy(manifest)
        m["primary_shards"].append(m["legacy_unpatched_shards"][0])
        verify_manifest(m, blob_map)
    tamper_names.append(expect_fail("legacy_shard_in_primary_set", t11))

    def t12():
        b = copy.deepcopy(local_bundle)
        b["runs"]["v2_n05"]["psi_end"] *= 1.10
        verify_local_checks(b)
    tamper_names.append(expect_fail("noise_insensitivity_violation", t12))

    def t13():
        b = copy.deepcopy(recheck_bundle)
        b["runs"]["orig_48_36_24"]["glm_stats"]["ch_max"] = 1.2
        verify_recheck_diagnostics(b)
    tamper_names.append(expect_fail("recheck_glm_ch_bound_violation", t13))

    def t14():
        b = copy.deepcopy(recheck_bundle)
        b["runs"]["v2_48_36_24"]["time_series"][-1]["vrec_phi_x0"] += 1.0e-3
        verify_recheck_diagnostics(b)
    tamper_names.append(expect_fail("recheck_upstream_bx_fd_mismatch", t14))

    def t15():
        b = copy.deepcopy(recheck_bundle)
        b["runs"]["v2_48_36_24"]["multi_sep"][0]["dy_exc_half"] += 1.0e-3
        verify_recheck_diagnostics(b)
    tamper_names.append(expect_fail("recheck_dinit_excess_mismatch", t15))

    # Deterministic report
    print("PC-014255 VERIFICATION: PASS (revision-1)")
    print(f"Manifest artifacts verified: {len(manifest['artifacts'])} ({sum(v['bytes'] for v in manifest['artifacts'].values())} bytes)")
    print("Source audit verified: solve.cpp (under-damped c_h^2 GLM + ez_res sign), solve_fixed.cpp (2x exp GLM + ez_res sign), solve_fixed_v2.cpp (Strang GLM + Ohm sign + diagnostics), diag_recheck.cpp (flux budget + multi-sep + GLM telemetry)")
    print("")
    print("PRIMARY PATCHED SHARDS (solve_fixed.cpp, n_pairs=4096, tmax=8.0):")
    print("NOTE: dpsi_* are box-contained |By| flux derivatives (NOT X-line reconnection rates); alpha_exc is for d_init=0.5 dy only (NOT intrinsic).")
    print("tid grid         SL     Pm   dpsi_ss dpsi_rise dpsi_end3  a_raw  a_exc a_early a_late  dz_half   d_in   d_st  em/em0 divb_max")
    for r in primary_rows:
        print(
            f"{r['task_id']:3d} {r['grid']:12s} {r['SL']:.0e} {r['Pm']:3.1f} "
            f"{r['dpsi_ss']:+9.5f} {r['dpsi_rise_net']:+9.5f} {r['dpsi_end3']:+9.5f} "
            f"{r['alpha_raw']:6.3f} {r['alpha_exc']:6.3f} {r['alpha_exc_early']:7.3f} {r['alpha_exc_late']:6.3f} "
            f"{r['dz_half']:8.2e} {r['d_in']:6.4f} {r['d_st']:6.4f} {r['em_ratio']:7.3f} {r['divb_max']:8.2e}"
        )
    print("")
    print("SEGREGATED LEGACY UNPATCHED SHARDS (solve.cpp; NOT mixed into primary):")
    print("tid grid         SL     Pm   dpsi_ss dpsi_rise dpsi_end3  a_raw  a_exc a_early a_late  dz_half   d_in   d_st  em/em0 divb_max")
    for r in legacy_rows:
        print(
            f"{r['task_id']:3d} {r['grid']:12s} {r['SL']:.0e} {r['Pm']:3.1f} "
            f"{r['dpsi_ss']:+9.5f} {r['dpsi_rise_net']:+9.5f} {r['dpsi_end3']:+9.5f} "
            f"{r['alpha_raw']:6.3f} {r['alpha_exc']:6.3f} {r['alpha_exc_early']:7.3f} {r['alpha_exc_late']:6.3f} "
            f"{r['dz_half']:8.2e} {r['d_in']:6.4f} {r['d_st']:6.4f} {r['em_ratio']:7.3f} {r['divb_max']:8.2e}"
        )
    print("")
    print("LOCAL 48x36x24 ARCHIVED CONTROLS (local_checks.json.gz, SL=1e4, Pm=1, tmax=8.0, n_pairs=512, seed=42):")
    print(f"  48x36x24-only divb ratio orig/fixed : {local_metrics['divb_ratio_orig_to_fixed_48_36_24']:.3f}x")
    print(f"  48x36x24-only divb ratio orig/v2    : {local_metrics['divb_ratio_orig_to_v2_48_36_24']:.3f}x")
    print(f"  v2 alpha_exc at d_init=0.5 dy       : {local_metrics['v2_alpha_exc_min']:.4f} - {local_metrics['v2_alpha_exc_max']:.4f}")
    print(f"  |psi_end(0.05)-psi_end(0)|/p0       : {local_metrics['noise_rel_psi_0_to_05']:.6f}")
    print(f"  |psi_end(cfl=0.15)-0.30|/0.30       : {local_metrics['cfl_rel_psi']:.6f}")
    print(f"  upstream Bx retention (v2)          : {local_metrics['bx_up_retention_48']:.4f}")
    print(f"  LV99 surviving pairs at L/2         : {local_metrics['n_surv_frac_48']:.4f}")
    print("")
    print("REVISION-1 RECHECK DIAGNOSTICS (recheck_diagnostics.json.gz, SL=1e4, Pm=1, tmax=8.0, seed=42):")
    print("  GLM specificity (ch_max < 1 and dt*damp_orig < dt*damp_intended = 0.8333 < 2.0 at cfl=0.30):")
    for k in ["orig_48_36_24_d04", "orig_48_36_24", "fixed_48_36_24", "v2_48_36_24_d02",
              "orig_48_36_24_cfl015", "orig_48_36_16", "orig_48_36_8", "fixed_48_36_8", "v2_48_36_8", "v2_96_72_8"]:
        r = recheck_bundle["runs"][k]
        gs = r["glm_stats"]
        print(f"    {k:21s} ch_max={gs['ch_max']:.4f} dt_d_orig={gs['dt_damp_orig_max']:.4f} "
              f"dt_d_int={gs['dt_damp_intended_max']:.4f} divb_max={gs['divb_max']:.5f} psi_glm_max={gs['psi_glm_max']:.5f}")
    print("  Flux budget (t >= 4.8 mean: -dPhi_x0/dt includes numerical + resistive dissipation):")
    for k in ["v2_48_36_24", "v2_48_36_8", "v2_96_72_8"]:
        w = recheck_bundle["runs"][k]["flux_budget"]["window_t_ge_4p8"]
        print(f"    {k:12s} -dPhi_x0/dt={w['vrec_phi_x0']:+.5f} -Ez_xl={w['neg_ez_tot_xline']:+.5f} "
              f"-Ez_res_xl={w['neg_ez_res_xline']:+.5f} Ez_num~={w['inferred_ez_num_xline']:+.5f} "
              f"-Ez_xwall+={w['neg_ez_xwall_pos']:+.5f} Ez_ywall+={w['ez_ywall_pos']:+.2e} dPsi_box/dt={w['dpsi_box_dt']:+.5f}")
    print("  Multi-separation alpha_exc range (d_init <= 0.01 dy up to 1.0-2.0 dy):")
    for k in ["orig_48_36_24", "fixed_48_36_24", "v2_48_36_24", "v2_96_72_8"]:
        ms = recheck_bundle["runs"][k]["multi_sep"]
        a_min = min(x["alpha_exc"] for x in ms)
        a_max = max(x["alpha_exc"] for x in ms)
        e_min = min(x["dy_exc_half"] for x in ms)
        e_max = max(x["dy_exc_half"] for x in ms)
        dz_m = recheck_bundle["runs"][k]["dz_rms_half_max_over_seps"]
        print(f"    {k:15s} alpha_exc=[{a_min:.3f}, {a_max:.3f}] dy_exc(L/2)=[{e_min:.5f}, {e_max:.5f}] dz_max={dz_m:.2e}")
    print("")
    print(f"FAIL-CLOSED TAMPER TESTS: {len(tamper_names)}/{len(tamper_names)} rejected")
    for idx, name in enumerate(tamper_names, 1):
        print(f"  [{idx:02d}] REJECTED {name}")


if __name__ == "__main__":
    main()
