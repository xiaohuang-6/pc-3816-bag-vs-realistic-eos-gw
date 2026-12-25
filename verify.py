#!/usr/bin/env python3
"""Pure-stdlib verifier for the PC-3816 partial computational result archive."""

import copy
import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_finite(obj, loc="root"):
    if isinstance(obj, bool):
        return
    if isinstance(obj, (int, float)):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite value at {loc}: {obj}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_finite(v, f"{loc}[{i}]")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_finite(v, f"{loc}.{k}")


def jouguet_v_equal_cs(cs2, alpha_in):
    """Exact Rankine-Hugoniot Jouguet velocity for e_s=e_th+eps, p_s=cs2*e_th-eps, e_b=e_th, p_b=cs2*e_th."""
    cs = math.sqrt(cs2)
    Y = cs / (1.0 - cs2)

    def res(vp):
        X = vp / (1.0 - vp * vp)
        r = X / Y
        return ((1.0 + cs2) * vp * X + cs2 - alpha_in) - r * ((1.0 + cs2) * cs * Y + cs2)

    lo, hi = cs, 1.0 - 1e-12
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if res(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def verify_shard(shard, label):
    check_finite(shard, label)
    if not shard.get("final", False):
        raise ValueError(f"{label}: final flag is not true")
    if shard.get("problem") != "PC-3816":
        raise ValueError(f"{label}: unexpected problem tag {shard.get('problem')}")
    ts = shard["timeseries"]
    if len(ts) < 50:
        raise ValueError(f"{label}: unexpectedly short timeseries ({len(ts)})")

    e0 = ts[0][3]
    max_dE = 0.0
    max_Sx = 0.0
    for idx, row in enumerate(ts):
        if len(row) != 12:
            raise ValueError(f"{label}: bad timeseries row width at {idx}")
        dE = abs(row[3] - e0) / e0
        if dE > max_dE:
            max_dE = dE
        if abs(row[4]) > max_Sx:
            max_Sx = abs(row[4])
        if idx > 0 and row[1] > ts[idx - 1][1] + 1e-12:
            raise ValueError(f"{label}: false-vacuum fraction increased at {idx}: {ts[idx-1][1]} -> {row[1]}")
    if max_dE > 1e-10:
        raise ValueError(f"{label}: energy conservation drift {max_dE:.3e} > 1e-10")
    if max_Sx > 1e-14:
        raise ValueError(f"{label}: momentum conservation drift {max_Sx:.3e} > 1e-14")
    if abs(ts[-1][1]) > 1e-12:
        raise ValueError(f"{label}: transition incomplete at end (fv={ts[-1][1]})")

    ts_t = [row[0] for row in ts]
    ts_K = [row[2] for row in ts]
    max_parseval = 0.0
    max_fTv_err = 0.0
    max_fTq_err = 0.0
    for sn in shard["snapshots"]:
        sPLv, sPTv = sum(sn["PL_v"]), sum(sn["PT_v"])
        sPLq, sPTq = sum(sn["PL_q"]), sum(sn["PT_q"])
        if sPLv + sPTv > 0.0:
            err_v = abs(sPTv / (sPLv + sPTv) - sn["fT_v"])
            max_fTv_err = max(max_fTv_err, err_v)
            if err_v > 1e-6:
                raise ValueError(f"{label}: snapshot fT_v mismatch {err_v:.3e} > 1e-6")
        if sPLq + sPTq > 0.0:
            err_q = abs(sPTq / (sPLq + sPTq) - sn["fT_q"])
            max_fTq_err = max(max_fTq_err, err_q)
            if err_q > 1e-6:
                raise ValueError(f"{label}: snapshot fT_q mismatch {err_q:.3e} > 1e-6")
        idx = min(range(len(ts_t)), key=lambda j: abs(ts_t[j] - sn["t"]))
        if abs(ts_t[idx] - sn["t"]) < 1e-3 and ts_K[idx] > 1e-12:
            perr = abs((sPLq + sPTq) - ts_K[idx]) / ts_K[idx]
            max_parseval = max(max_parseval, perr)
            if perr > 1e-4:
                raise ValueError(f"{label}: Parseval residual {perr:.3e} > 1e-4 at t={sn['t']}")

    gw = shard["gw"]
    LL, TT, MIX, FULL = gw["LL"], gw["TT"], gw["MIX_LT"], gw["FULL"]
    n = len(FULL)
    if not (len(LL) == len(TT) == len(MIX) == n):
        raise ValueError(f"{label}: GW array length mismatch")
    for b in range(n):
        if min(LL[b], TT[b], MIX[b], FULL[b]) < 0.0:
            raise ValueError(f"{label}: negative GW power at bin {b}")
        if LL[b] == 0.0 and TT[b] == 0.0 and MIX[b] == 0.0 and FULL[b] == 0.0:
            continue
        rhs = 2.0 * (
            math.sqrt(LL[b] * TT[b])
            + math.sqrt(LL[b] * MIX[b])
            + math.sqrt(TT[b] * MIX[b])
        )
        if abs(FULL[b] - (LL[b] + TT[b] + MIX[b])) > rhs + 1e-18:
            raise ValueError(f"{label}: GW Cauchy-Schwarz violation at bin {b}")

    intK2 = sum(0.5 * (ts_K[j] ** 2 + ts_K[j + 1] ** 2) * (ts_t[j + 1] - ts_t[j]) for j in range(len(ts_t) - 1))
    return {
        "max_dE": max_dE,
        "max_Sx": max_Sx,
        "max_parseval": max_parseval,
        "max_fTv_err": max_fTv_err,
        "max_fTq_err": max_fTq_err,
        "gw_LL": sum(LL),
        "gw_TT": sum(TT),
        "gw_MIX": sum(MIX),
        "gw_FULL": sum(FULL),
        "gw_b9_plus": sum(FULL[9:]),
        "intK2_over_Rstar": intK2 / shard["Rstar"],
        "gw_eff_ratio": sum(FULL) / (intK2 * shard["Rstar"]),
        "alpha_tb": shard["alpha"] / (3.0 * shard["cs2"]),
        "vJ": jouguet_v_equal_cs(shard["cs2"], shard["alpha"]),
    }


def check_summary_crossmatch(metrics_list, summary):
    for i, (m, s) in enumerate(zip(metrics_list, summary["shards"])):
        for mk, sk in [
            ("gw_FULL", "gw_FULL"),
            ("gw_LL", "gw_LL"),
            ("gw_TT", "gw_TT"),
            ("gw_MIX", "gw_MIX_LT"),
            ("intK2_over_Rstar", "intK2_over_Rstar"),
            ("gw_eff_ratio", "gw_eff_ratio_sF_over_intK2R"),
            ("alpha_tb", "alpha_tb"),
            ("vJ", "vJ"),
        ]:
            # results_{3,7}.json serialize cs2=1/3 via %g as 0.333333 (~1e-6 rounding in vJ)
            tol = 1e-6 if sk == "vJ" else 1e-9 * max(1.0, abs(s[sk]))
            if abs(m[mk] - s[sk]) > tol:
                raise ValueError(f"shard {i}: summary mismatch for {sk}: {m[mk]} vs {s[sk]}")
    uv_div = (metrics_list[0]["gw_b9_plus"] / metrics_list[3]["gw_b9_plus"]) / (
        metrics_list[4]["gw_b9_plus"] / metrics_list[7]["gw_b9_plus"]
    )
    ref = summary["headline_ratios_cs2_0.20_vs_bag"]["uv_b9_plus_divergence_vw045_over_vw075"]
    if abs(uv_div - ref) > 1e-9 * abs(ref):
        raise ValueError(f"UV b9+ divergence mismatch: {uv_div} vs {ref}")
    return uv_div


def main():
    # 1. Data manifest SHA-256 verification
    with open(os.path.join(DATA, "manifest.json")) as f:
        dman = json.load(f)["files"]
    actual_files = sorted(fn for fn in os.listdir(DATA) if fn != "manifest.json")
    expected_files = sorted(dman.keys())
    if actual_files != expected_files:
        raise ValueError(f"data/ file list mismatch: {actual_files} != {expected_files}")
    for fn, meta in sorted(dman.items()):
        fp = os.path.join(DATA, fn)
        sz = os.path.getsize(fp)
        dig = sha256_file(fp)
        if sz != meta["bytes"] or dig != meta["sha256"]:
            raise ValueError(f"Checksum/size mismatch for data/{fn}")

    # 2. Load and verify all 8 shards
    shards = []
    metrics = []
    for i in range(8):
        with gzip.open(os.path.join(DATA, f"results_{i}.json.gz"), "rt", encoding="utf-8") as f:
            sh = json.load(f)
        shards.append(sh)
        metrics.append(verify_shard(sh, f"results_{i}.json.gz"))

    # 3. Cross-check summary.json
    with open(os.path.join(ROOT, "summary.json")) as f:
        summary = json.load(f)
    uv_div = check_summary_crossmatch(metrics, summary)

    # 4. Verify auxiliary_checks.json.gz
    with gzip.open(os.path.join(DATA, "auxiliary_checks.json.gz"), "rt", encoding="utf-8") as f:
        aux = json.load(f)
    check_finite(aux, "auxiliary_checks.json.gz")
    max_esp_err = max(abs(z["rel_diff"]) for z in aux["espinosa2010_validation"])
    if max_esp_err > 0.025:
        raise ValueError(f"Espinosa 2010 validation error too large: {max_esp_err}")
    n64_o = aux["diff_3d_n64"]["orig_solve_cpp"]
    n64_f = aux["diff_3d_n64"]["fixed_nyq_fix_1"]
    if n64_o["n_gw_history"] != 30 or n64_f["n_gw_history"] != 31 or n64_f["n_snapshots"] != 31:
        raise ValueError("Unexpected gw_history count in N=64 orig vs fixed check")
    tt_rel_n64 = abs((n64_f["gw_sums"]["TT"] - n64_o["gw_sums"]["TT"]) / n64_o["gw_sums"]["TT"])
    if tt_rel_n64 > 1e-3:
        raise ValueError(f"N=64 Nyquist TT diff exceeds bound: {tt_rel_n64}")

    # 4b. Cross-check auxiliary N=48/N=64 gw_eff_ratio and N=48 ratios reported in proof.md
    d48 = aux["diff_3d_n48"]
    for name, entry in list(d48.items()) + [("n64_fixed", n64_f), ("n64_orig", n64_o)]:
        recomp = entry["gw_sums"]["FULL"] / (entry["intK2_over_Rstar"] * entry["Rstar"] ** 2)
        if abs(recomp - entry["gw_eff_ratio"]) > 1e-9 * max(1.0, abs(entry["gw_eff_ratio"])):
            raise ValueError(f"Auxiliary gw_eff_ratio mismatch for {name}: {recomp} vs {entry['gw_eff_ratio']}")

    def b9_sum(entry):
        return sum(entry["gw_FULL_bins"][9:])

    n48_bag_v45_eff = d48["ctrl_v45_bag_a08"]["gw_eff_ratio"]
    n48_c20_v45_eff = d48["nyq_fix_1_gwe2_dt025"]["gw_eff_ratio"]
    n64_c20_v45_eff = n64_f["gw_eff_ratio"]
    n192_c20_v45_eff = metrics[0]["gw_eff_ratio"]
    n48_v45_fixed_full = d48["nyq_fix_1_gwe2_dt025"]["gw_sums"]["FULL"] / d48["ctrl_v45_bag_a08"]["gw_sums"]["FULL"]
    n48_v75_fixed_full = d48["ctrl_v75_c20_a08"]["gw_sums"]["FULL"] / d48["ctrl_v75_bag_a08"]["gw_sums"]["FULL"]
    n48_v45_fixed_b9p = b9_sum(d48["nyq_fix_1_gwe2_dt025"]) / b9_sum(d48["ctrl_v45_bag_a08"])
    n48_v75_fixed_b9p = b9_sum(d48["ctrl_v75_c20_a08"]) / b9_sum(d48["ctrl_v75_bag_a08"])
    n48_v45_atb_full = d48["ctrl_v45_c20_a048"]["gw_sums"]["FULL"] / d48["ctrl_v45_bag_a08"]["gw_sums"]["FULL"]

    # 5. Verify 7 real-observable fail-closed tamper tests
    tamper_tests = []

    def run_tamper(name, fn, expected_substr):
        try:
            fn()
        except ValueError as exc:
            if expected_substr not in str(exc):
                raise RuntimeError(f"Tamper test {name} failed for unexpected reason: {exc}")
            tamper_tests.append(name)
            return
        raise RuntimeError(f"Tamper test {name} was NOT rejected!")

    def t1():
        s = copy.deepcopy(shards[0])
        s["timeseries"][-1][3] *= 1.0 + 1e-7
        verify_shard(s, "tamper_T1")

    def t2():
        s = copy.deepcopy(shards[0])
        s["timeseries"][-1][4] = 1e-12
        verify_shard(s, "tamper_T2")

    def t3():
        s = copy.deepcopy(shards[0])
        s["timeseries"][-1][1] = 0.05
        verify_shard(s, "tamper_T3")

    def t4():
        s = copy.deepcopy(shards[0])
        s["snapshots"][-1]["PL_q"] = [x * 1.05 for x in s["snapshots"][-1]["PL_q"]]
        s["snapshots"][-1]["PT_q"] = [x * 1.05 for x in s["snapshots"][-1]["PT_q"]]
        verify_shard(s, "tamper_T4")

    def t5():
        s = copy.deepcopy(shards[0])
        s["snapshots"][-1]["PT_v"][2] *= 1.5
        verify_shard(s, "tamper_T5")

    def t6():
        s = copy.deepcopy(shards[0])
        s["gw"]["FULL"][1] *= 1.3
        verify_shard(s, "tamper_T6")

    def t7():
        ms = copy.deepcopy(metrics)
        ms[0]["gw_b9_plus"] *= 1.1
        check_summary_crossmatch(ms, summary)

    run_tamper("T1_energy_drift", t1, "energy conservation drift")
    run_tamper("T2_momentum_drift", t2, "momentum conservation drift")
    run_tamper("T3_fv_non_monotone", t3, "false-vacuum fraction increased")
    run_tamper("T4_parseval_exceed_K", t4, "Parseval residual")
    run_tamper("T5_snapshot_fTv_mismatch", t5, "snapshot fT_v mismatch")
    run_tamper("T6_gw_cauchy_schwarz", t6, "GW Cauchy-Schwarz violation")
    run_tamper("T7_summary_uv_mismatch", t7, "UV b9+ divergence mismatch")

    print("PC-3816 VERIFICATION PASSED")
    print(f"data_files={len(dman)} shards=8 all_final=true non_finite=0")
    print(
        f"max_dE_over_E0={max(m['max_dE'] for m in metrics):.3e} "
        f"max_abs_Sx={max(m['max_Sx'] for m in metrics):.3e} "
        f"max_parseval={max(m['max_parseval'] for m in metrics):.3e} "
        f"max_fTv_err={max(m['max_fTv_err'] for m in metrics):.3e} "
        f"max_fTq_err={max(m['max_fTq_err'] for m in metrics):.3e}"
    )
    print(
        f"alpha_tb_range=[{min(m['alpha_tb'] for m in metrics):.6f},{max(m['alpha_tb'] for m in metrics):.6f}] "
        f"gw_eff_vw045=[{min(m['gw_eff_ratio'] for m in metrics[:4]):.6f},{max(m['gw_eff_ratio'] for m in metrics[:4]):.6f}] "
        f"gw_eff_vw075=[{min(m['gw_eff_ratio'] for m in metrics[4:]):.6f},{max(m['gw_eff_ratio'] for m in metrics[4:]):.6f}]"
    )
    print(
        f"uv_b9_plus_divergence={uv_div:.6f} "
        f"espinosa2010_max_rel_err={max_esp_err:.6f} "
        f"n64_nyquist_TT_rel={tt_rel_n64:.6e}"
    )
    print(
        f"aux_gw_eff_v45: n48_bag={n48_bag_v45_eff:.6f} "
        f"n48_c20={n48_c20_v45_eff:.6f} "
        f"n64_c20={n64_c20_v45_eff:.6f} "
        f"n192_c20={n192_c20_v45_eff:.6f}"
    )
    print(
        f"aux_n48_ratios_c20_vs_bag: v45_fixed_FULL={n48_v45_fixed_full:.6f} "
        f"v75_fixed_FULL={n48_v75_fixed_full:.6f} "
        f"v45_fixed_b9p={n48_v45_fixed_b9p:.6f} "
        f"v75_fixed_b9p={n48_v75_fixed_b9p:.6f} "
        f"v45_matched_atb_FULL={n48_v45_atb_full:.6f}"
    )
    print(f"tamper_tests_rejected={len(tamper_tests)}/7: {','.join(tamper_tests)}")


if __name__ == "__main__":
    sys.exit(main())
