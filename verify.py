#!/usr/bin/env python3
"""Pure-stdlib verifier and fail-closed tamper suite for PC-014255."""

import copy
import gzip
import hashlib
import json
import math
import os
import sys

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
        fd = (ts[i]["psi"] - ts[i - 1]["psi"]) / (ts[i]["t"] - ts[i - 1]["t"])
        assert abs(ts[i]["vrec_psi"] - fd) < 1e-6, f"vrec_psi FD mismatch at idx={i}"

    # Divergence bound (primary patched vs legacy unpatched)
    divb_max = max(r["divb_err"] for r in ts)
    assert all(r["divb_err"] >= 0.0 for r in ts), "negative divb_err"
    divb_cap = 0.010 if is_legacy else 0.012
    assert divb_max <= divb_cap, f"divb_max={divb_max} exceeds cap={divb_cap}"

    # Steady-state window (t >= 0.6 * tmax)
    t_cut = 0.6 * p["tmax"]
    ss_rows = [r for r in ts if r["t"] >= t_cut]
    assert len(ss_rows) >= 16, "steady-state window too short"
    ss_vrec = sum(r["vrec_psi"] for r in ss_rows) / len(ss_rows)
    ss_vin = sum(r["vin"] for r in ss_rows) / len(ss_rows)
    ss_din = sum(r["delta_inner"] for r in ss_rows) / len(ss_rows)
    ss_dst = sum(r["delta_stoch"] for r in ss_rows) / len(ss_rows)
    assert abs(s["steady_vrec_psi_over_va"] - ss_vrec) < 1e-6, "steady_vrec_psi mismatch"
    assert abs(s["steady_vin_over_va"] - ss_vin) < 1e-6, "steady_vin mismatch"
    assert abs(s["steady_delta_inner_over_L"] - ss_din) < 1e-6, "steady_delta_inner mismatch"
    assert abs(s["steady_delta_stoch_over_L"] - ss_dst) < 1e-6, "steady_delta_stoch mismatch"

    # Field-line dispersion identities
    sv, dy, dz = fl["s"], fl["dy_rms"], fl["dz_rms"]
    assert len(sv) == 81 and len(dy) == 81 and len(dz) == 81, "expected 81 arc-length samples"
    assert abs(sv[0]) < 1e-12 and abs(sv[-1] - 0.5) < 1e-12, "bad arc-length range"
    d0_exp = 0.5 * (p["ly"] / p["ny"])
    assert abs(dy[0] - d0_exp) < 1e-6, f"initial pair offset dy[0]={dy[0]} != {d0_exp}"
    assert abs(s["lv99_delta_y_half_L"] - dy[-1]) < 1e-7, "lv99_delta_y_half_L mismatch"
    assert abs(s["lv99_delta_z_half_L"] - dz[-1]) < 1e-8, "lv99_delta_z_half_L mismatch"
    assert abs(s["lv99_predicted_vrec_over_va"] - dy[-1] / p["lx"]) < 1e-7, "vrec_lv mismatch"
    c_lv_exp = s["steady_vrec_psi_over_va"] / s["lv99_predicted_vrec_over_va"]
    assert abs(s["implied_C_LV_ratio"] - c_lv_exp) < 1e-6, "implied_C_LV_ratio mismatch"

    # Exact raw OLS Richardson fit check (indices [16, 64] for ns=80)
    ns = len(sv) - 1
    i_lo, i_hi = max(2, ns // 5), (4 * ns) // 5
    a_raw, r2_raw = ols_loglog_slope(
        [math.log(sv[i]) for i in range(i_lo, i_hi + 1)],
        [math.log(dy[i]) for i in range(i_lo, i_hi + 1)],
    )
    assert abs(s["lv99_richardson_alpha"] - a_raw) < 1e-5, "richardson_alpha mismatch"

    # d_init-subtracted excess dispersion check (proves linear/ballistic ~0.82-0.99, NOT Richardson 1.5)
    dy_exc = [math.sqrt(max(0.0, y * y - dy[0] * dy[0])) for y in dy]
    a_exc, r2_exc = ols_loglog_slope(
        [math.log(sv[i]) for i in range(i_lo, i_hi + 1)],
        [math.log(dy_exc[i]) for i in range(i_lo, i_hi + 1)],
    )
    assert r2_exc >= 0.97, f"poor excess log-log fit R2={r2_exc}"
    assert 0.80 <= a_exc <= 1.05, f"unexpected alpha_exc={a_exc}"

    # Quasi-2.5D / non-turbulent & open-boundary diagnostics
    assert dz[-1] <= 1.0e-4, f"unexpectedly large z-wandering dz={dz[-1]}"
    assert ss_dst < ss_din, "expected delta_stoch < delta_inner in this quasi-2.5D state"
    em_ratio = ts[-1]["e_mag"] / ts[0]["e_mag"]
    assert 0.35 <= em_ratio <= 0.45, f"unexpected e_mag retention ratio={em_ratio}"
    # Ohm's law sign bug present in archived solve.cpp / solve_fixed.cpp (ez_res > 0 while ez_lam, ez_turb < 0)
    last = ts[-1]
    assert last["ez_lam"] < 0.0 and last["ez_turb"] < 0.0 and last["ez_res"] > 0.0, "unexpected final ez signs"

    # Rising phase after initial GEM trigger decay minimum
    psi_min_row = min(ts, key=lambda r: r["psi"])
    rising = [r for r in ts if r["t"] > psi_min_row["t"] + 1e-9]
    assert len(rising) >= 5, "missing rising reconnection phase"
    vrec_rise_net = (ts[-1]["psi"] - psi_min_row["psi"]) / (ts[-1]["t"] - psi_min_row["t"])
    vrec_end3 = sum(r["vrec_psi"] for r in ts[-3:]) / 3.0
    vrec_lv_exc = dy_exc[-1] / p["lx"]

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
        "vrec_ss": s["steady_vrec_psi_over_va"],
        "vrec_rise_net": vrec_rise_net,
        "vrec_end3": vrec_end3,
        "vrec_lv_raw": s["lv99_predicted_vrec_over_va"],
        "vrec_lv_exc": vrec_lv_exc,
        "alpha_raw": a_raw,
        "r2_raw": r2_raw,
        "alpha_exc": a_exc,
        "r2_exc": r2_exc,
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

    # GLM divergence-cleaning bug fix checks
    assert orig["divb_max"] / fix["divb_max"] > 8.0, "expected >8x divb reduction from solve_fixed.cpp"
    assert orig["divb_max"] / v2["divb_max"] > 9.0, "expected >9x divb reduction from solve_fixed_v2.cpp"
    assert v2["divb_max"] < fix["divb_max"], "expected Strang split in v2 to lower divb_max vs fixed"

    # Ohm's law sign fix check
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

    # Time-step convergence check (cfl=0.15 vs 0.30)
    assert abs(v2_cfl["psi_end"] - v2["psi_end"]) / v2["psi_end"] < 0.01, "CFL psi_end mismatch"
    assert abs(v2_cfl["e_mag_end"] - v2["e_mag_end"]) / v2["e_mag_end"] < 0.01, "CFL e_mag_end mismatch"

    # Open-boundary flux loss & LV99 survivorship bias checks
    assert v2["bx_up_end"] / v2["bx_up_t0"] < 0.35, "expected strong upstream Bx drop at 48x36x24"
    assert v2["n_surv_half_L"] / v2["n_surv_t0"] < 0.45, "expected <45% LV99 pair survival at s=L/2"
    assert v2["by_zfluc_rms_end"] < 1.0e-4, "expected tiny z-fluctuations in quasi-2.5D state"

    return {
        "divb_ratio_orig_to_fixed": orig["divb_max"] / fix["divb_max"],
        "divb_ratio_orig_to_v2": orig["divb_max"] / v2["divb_max"],
        "noise_rel_psi_0_to_05": abs(v2_05["psi_end"] - v2_0["psi_end"]) / v2_0["psi_end"],
        "cfl_rel_psi": abs(v2_cfl["psi_end"] - v2["psi_end"]) / v2["psi_end"],
        "bx_up_retention_48": v2["bx_up_end"] / v2["bx_up_t0"],
        "n_surv_frac_48": v2["n_surv_half_L"] / v2["n_surv_t0"],
    }


def verify_sources(src_orig, src_fixed, src_v2):
    assert "const double cp2_inv = 1.0 / (0.18 * hmin * 1.0);" in src_orig
    assert "du[7] -= psi_damp * g.u[c + 7];" in src_orig
    assert "d.ez_res = -eta * jz_mean_y[jm];" in src_orig

    assert "const double psi_decay = std::exp(-dt * ch / (cr_glm * hmin));" in src_fixed
    assert "if (!std::isfinite(fx) || !std::isfinite(fy) || !std::isfinite(fz))" in src_fixed
    assert "d.ez_res = -eta * jz_mean_y[jm];" in src_fixed

    assert "const double psi_half = std::exp(-0.5 * dt * ch / (cr_glm * hmin));" in src_v2
    assert "d.ez_res = eta * 0.5 * (jz_mean_y[jm - 1] + jz_mean_y[jm]);" in src_v2
    assert "dy_rms_excess" in src_v2 and "n_surv" in src_v2 and "bx_up_mean" in src_v2 and "by_zfluc_rms" in src_v2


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
    verify_sources(src_orig, src_fixed, src_v2)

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

    # 12 fail-closed tamper tests perturbing real observables / manifests / invariants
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
    tamper_names.append(expect_fail("vrec_psi_fd_mismatch", t4))

    def t5():
        d = copy.deepcopy(base_doc)
        d["summary"]["steady_vrec_psi_over_va"] += 1.0e-3
        verify_shard(d, False)
    tamper_names.append(expect_fail("steady_window_avg_mismatch", t5))

    def t6():
        d = copy.deepcopy(base_doc)
        d["summary"]["lv99_predicted_vrec_over_va"] *= 1.1
        verify_shard(d, False)
    tamper_names.append(expect_fail("vrec_lv_identity_mismatch", t6))

    def t7():
        d = copy.deepcopy(base_doc)
        d["summary"]["implied_C_LV_ratio"] += 0.05
        verify_shard(d, False)
    tamper_names.append(expect_fail("implied_c_lv_mismatch", t7))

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

    # Deterministic report
    print("PC-014255 VERIFICATION: PASS")
    print(f"Manifest artifacts verified: {len(manifest['artifacts'])} ({sum(v['bytes'] for v in manifest['artifacts'].values())} bytes)")
    print(f"Source audit verified: solve.cpp (GLM bug + ez_res sign), solve_fixed.cpp (GLM fix + ez_res sign), solve_fixed_v2.cpp (Strang GLM + Ohm sign + diagnostics)")
    print("")
    print("PRIMARY PATCHED SHARDS (solve_fixed.cpp, n_pairs=4096, tmax=8.0):")
    print("tid grid         SL     Pm  vrec_ss  vrec_rise vrec_end3 vrec_lv_r vrec_lv_e a_raw a_exc R2_exc  dz_half   d_in   d_st  em/em0 divb_max")
    for r in primary_rows:
        print(
            f"{r['task_id']:3d} {r['grid']:12s} {r['SL']:.0e} {r['Pm']:3.1f} "
            f"{r['vrec_ss']:+8.5f} {r['vrec_rise_net']:+9.5f} {r['vrec_end3']:+9.5f} "
            f"{r['vrec_lv_raw']:9.5f} {r['vrec_lv_exc']:9.5f} "
            f"{r['alpha_raw']:5.3f} {r['alpha_exc']:5.3f} {r['r2_exc']:6.4f} "
            f"{r['dz_half']:8.2e} {r['d_in']:6.4f} {r['d_st']:6.4f} {r['em_ratio']:7.3f} {r['divb_max']:8.2e}"
        )
    print("")
    print("SEGREGATED LEGACY UNPATCHED SHARDS (solve.cpp, buggy cp2_inv GLM damping; NOT mixed into primary):")
    print("tid grid         SL     Pm  vrec_ss  vrec_rise vrec_end3 vrec_lv_r vrec_lv_e a_raw a_exc R2_exc  dz_half   d_in   d_st  em/em0 divb_max")
    for r in legacy_rows:
        print(
            f"{r['task_id']:3d} {r['grid']:12s} {r['SL']:.0e} {r['Pm']:3.1f} "
            f"{r['vrec_ss']:+8.5f} {r['vrec_rise_net']:+9.5f} {r['vrec_end3']:+9.5f} "
            f"{r['vrec_lv_raw']:9.5f} {r['vrec_lv_exc']:9.5f} "
            f"{r['alpha_raw']:5.3f} {r['alpha_exc']:5.3f} {r['r2_exc']:6.4f} "
            f"{r['dz_half']:8.2e} {r['d_in']:6.4f} {r['d_st']:6.4f} {r['em_ratio']:7.3f} {r['divb_max']:8.2e}"
        )
    print("")
    print("LOCAL 48x36x24 DIFFERENTIAL CHECKS (SL=1e4, Pm=1, tmax=8.0, n_pairs=512, seed=42):")
    print(f"  divb_max reduction orig/fixed : {local_metrics['divb_ratio_orig_to_fixed']:.3f}x")
    print(f"  divb_max reduction orig/v2    : {local_metrics['divb_ratio_orig_to_v2']:.3f}x")
    print(f"  |psi_end(0.05)-psi_end(0)|/p0 : {local_metrics['noise_rel_psi_0_to_05']:.6f}")
    print(f"  |psi_end(cfl=0.15)-0.30|/0.30 : {local_metrics['cfl_rel_psi']:.6f}")
    print(f"  upstream Bx retention (v2)    : {local_metrics['bx_up_retention_48']:.4f}")
    print(f"  LV99 surviving pairs at L/2   : {local_metrics['n_surv_frac_48']:.4f}")
    print("")
    print(f"FAIL-CLOSED TAMPER TESTS: {len(tamper_names)}/{len(tamper_names)} rejected")
    for idx, name in enumerate(tamper_names, 1):
        print(f"  [{idx:02d}] REJECTED {name}")


if __name__ == "__main__":
    main()
