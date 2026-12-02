"""Pack the read-out-lead review into one self-contained folder.

    python lead_bundle.py

Everything the lead review concluded, reduced to flat CSV plus a manifest, so that the
figures and the text can be regenerated from the folder alone - no network share, no box
cache, no viewer, no Abaqus export. Run it after preheat_lead.py, lead_profile.py and
export_sim_endmodes.py timed.

Reads
-----
figures/readings_w9.csv        the 4350 readings behind Figure 15a, each with its preset
figures/readings_lt_w9.csv     the same positions from LT alone, with the saturation flag
analysis/measured_grid_w9.json the case means the paper compares against
analysis/lead_measured.json    the measured dT/dlead, paired out of the box cache
analysis/lead_profile.json     the same along a bidirectional vector
analysis/sim_points_timed.csv  the simulated region at any lead
analysis/sim_points_paper.csv  the published simulated side (rows with rule == 1)

Writes handoff_lead/ - see HANDOFF.md in it.

Conventions named here and nowhere else
---------------------------------------
published    exactly what the paper did: LT where it is used, HT from the turnaround to
             the hand-over, each reading at its own preset lead
recommended  the same source mix, every LT reading moved to 1.379 ms with the measured
             per-case gradient, HT left where its calibration range pins it
lt_common    LT alone, every reading at 1.379 ms: the proposal for Figures 15a and 15b
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import csv
import json
import os
import shutil

import numpy as np

import lead_study as ls

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(lpbf_paths.HERE, "results", "figures_15")
A, FIG = ls.A, ls.FIG
TARGET = ls.TARGET
PX_UM = 42.0
SIM_LEN_UM = 377.5
SIM_OFFSET_UM = {"uni": 0.0, "bidi": 50.0}


def wcsv(name, header, rows):
    p = os.path.join(OUT, name)
    with open(p, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    return {"file": name, "rows": len(rows), "columns": header,
            "bytes": os.path.getsize(p)}


def num(x, n=3):
    return "" if x is None else round(float(x), n)


def case_parts(c):
    ppc, scan, L = c.split("|")
    return int(ppc), scan, float(L)


def sim_effective_lead(scan, V):
    return (SIM_OFFSET_UM[scan] + 0.5 * SIM_LEN_UM) / float(V)


# --------------------------------------------------------------------- per reading
def reading_rows(reads, move_to, move_lt_only, with_sat):
    head = ["case", "ppc", "P", "V", "scan", "L_mm", "line", "idx", "dL_mm", "frac",
            "src", "lead_ms", "lead_used_ms", "grad_K_per_ms", "T_C_published",
            "T_C", "hrt_ms", "tau_ms", "central"]
    if with_sat:
        head.append("sat")
    rows = []
    for c in sorted(reads, key=lambda k: (case_parts(k)[0], case_parts(k)[1],
                                          -case_parts(k)[2])):
        ppc, scan, L = case_parts(c)
        g = ls.gradient(c)
        for r in reads[c]:
            mv = bool(move_to) and (r["src"] == "LT" or not move_lt_only)
            used = TARGET if mv else r["lead"]
            T = r["T"] + (g * (TARGET - r["lead"]) if mv else 0.0)
            row = [c, ppc, ls.PPC[ppc][0], r["V"], scan, "%g" % L, r["line"], r["idx"],
                   num(r["dL"], 5), num(r["f"], 5), r["src"], num(r["lead"]),
                   num(used), num(g, 2), num(r["T"], 3), num(T, 3), num(r["hrt"], 5),
                   num(r["hrt"] - used, 5), 1 if 0.25 <= r["f"] <= 0.75 else 0]
            if with_sat:
                row.append(1 if r["sat"] else 0)
            rows.append(row)
    return head, rows


# the reading tables carry line/idx, which load_readings drops: read them again
def reload_with_ids(name, lt_only):
    out = {}
    with open(os.path.join(FIG, name), newline="") as fh:
        for r in csv.DictReader(fh):
            V, L = int(float(r["V"])), float(r["L_mm"])
            src = "LT" if lt_only else r["src"]
            out.setdefault("%s|%s|%g" % (r["ppc"], r["scan"], L), []).append(
                {"T": float(r["T_C"]), "src": src, "f": float(r["dL_mm"]) / L,
                 "dL": float(r["dL_mm"]), "hrt": float(r["hrt_ms"]),
                 "lead": ls.lead_of(src, r["scan"], V), "sat": r.get("sat") == "1",
                 "V": V, "scan": r["scan"], "L": L,
                 "line": int(r["line"]), "idx": int(r["idx"])})
    return out


def main():
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    man = {"what": "the read-out lead of the pre-heat measurement: how it was set, what "
                   "it is worth, and what a homogeneous one costs",
           "built": "lead_bundle.py", "built_from": {}, "files": [], "numbers": {}}

    pub = reload_with_ids("readings_w9.csv", False)
    lt = reload_with_ids("readings_lt_w9.csv", True)
    meas = ls.meas
    CASES = ls.CASES

    # ------------------------------------------------------------ 1  the lead itself
    rows = []
    for (cfg, scan, V), dn in sorted(ls.DN.items()):
        f = ls.MS[cfg]
        rows.append([cfg, scan, V, dn, num(f, 5), num(dn * f, 4),
                     num(V * dn * f, 1), num(V * dn * f / PX_UM, 2),
                     num(sim_effective_lead(scan, V), 4)])
    man["files"].append(wcsv(
        "lead_table.csv",
        ["preset", "scan", "V_mms", "dn_frames", "frame_ms", "lead_ms",
         "standoff_um", "standoff_px", "sim_effective_lead_ms"], rows))

    # ------------------------------------------------------------ 2  the readings
    for name, reads, mv, lto, sat in (
            ("readings_published.csv", pub, None, False, False),
            ("readings_recommended.csv", pub, TARGET, True, False),
            ("readings_lt_common.csv", lt, TARGET, False, True)):
        h, r = reading_rows(reads, mv, lto, sat)
        man["files"].append(wcsv(name, h, r))

    # ------------------------------------------------------------ 3  the cases
    m_pub = ls.case_mean(pub)
    m_rec = ls.case_mean(pub, move_to=TARGET, move_lt_only=True)
    m_all = ls.case_mean(pub, move_to=TARGET)
    m_lt = ls.case_mean(lt, move_to=TARGET)
    m_lt0 = ls.case_mean(lt)
    sim_t = {c: ls.sim_at(c, TARGET) for c in CASES}
    rows = []
    for c in CASES:
        ppc, scan, L = case_parts(c)
        V = ls.PPC[ppc][1]
        cen = [r for r in pub.get(c, []) if 0.25 <= r["f"] <= 0.75]
        cl = [r for r in lt.get(c, []) if 0.25 <= r["f"] <= 0.75]
        g = ls.grad.get(c)
        rows.append([
            c, ppc, ls.PPC[ppc][0], V, scan, "%g" % L,
            num(ls.hrt_of(scan, L, V, L / 2.0), 4),
            len(pub.get(c, [])), len(cen), len(cl),
            num(np.mean([r["lead"] for r in cen]), 4) if cen else "",
            num(100.0 * np.mean([r["src"] != "LT" for r in cen]), 1) if cen else "",
            num(100.0 * np.mean([r["sat"] for r in cl]), 1) if cl else "",
            num(ls.gradient(c), 2), "own" if g else "length_mean",
            num(g["lead_a"], 4) if g else "", num(g["lead_b"], 4) if g else "",
            num(meas[c], 2), num(m_pub.get(c), 2), num(m_rec.get(c), 2),
            num(m_all.get(c), 2), num(m_lt0.get(c), 2), num(m_lt.get(c), 2),
            num(ls.sim_pub.get(c), 2), num(sim_t.get(c), 2),
            num(sim_effective_lead(scan, V), 4)])
    man["files"].append(wcsv(
        "cases.csv",
        ["case", "ppc", "P_W", "V_mms", "scan", "L_mm", "hrt_mid_ms", "n_readings",
         "n_central", "n_central_lt", "mean_lead_ms", "ht_share_pct", "lt_sat_pct",
         "grad_K_per_ms", "grad_source", "grad_lead_a_ms", "grad_lead_b_ms",
         "meas_grid_published", "meas_published", "meas_recommended", "meas_all_moved",
         "meas_lt_own_leads", "meas_lt_common", "sim_published", "sim_at_1379",
         "sim_effective_lead_ms"], rows))

    # ------------------------------------------------- 4  the gradient, meas vs sim
    rows = []
    for c in CASES:
        g = ls.grad.get(c)
        if not g or c not in ls.ser:
            continue
        a, b = g["lead_a"], g["lead_b"]
        sa, sb = ls.sim_at(c, a), ls.sim_at(c, b)
        if sa is None or sb is None:
            continue
        gs = (sb - sa) / (b - a)
        ppc, scan, L = case_parts(c)
        rows.append([c, ppc, scan, "%g" % L, num(a, 4), num(b, 4),
                     num(g["per_ms"], 2), g["n"], num(gs, 2),
                     num(gs / g["per_ms"], 3), num(sa, 2), num(sb, 2)])
    man["files"].append(wcsv(
        "gradient_cases.csv",
        ["case", "ppc", "scan", "L_mm", "lead_a_ms", "lead_b_ms", "measured_K_per_ms",
         "n_points", "simulated_K_per_ms", "ratio_sim_over_meas", "sim_T_at_a",
         "sim_T_at_b"], rows))
    gm = np.array([float(r[6]) for r in rows])
    gs = np.array([float(r[8]) for r in rows])

    # ------------------------------------------------- 5  the knee: dn-1 against dn+1
    lm = json.load(open(os.path.join(A, "lead_measured.json")))
    rows = []
    for m, v in sorted(lm["masters"].items()):
        if v["config"] != "LT":
            continue
        scan = "bidi" if "bidi" in m else "uni"
        toks = m.replace("_", " ").split()
        P = int([t for t in toks if t.endswith("W")][0][:-1])
        V = int([t for t in toks if t.endswith("mms")][0][:-3])
        n = ls.PPC_OF[(152 if P == 150 else P, V)]
        fr = v["frame_ms"]
        for zi, z in sorted(v["zones"].items()):
            a, b = z.get("shift-1"), z.get("shift+1")
            if z["points"] < 8:
                continue
            ok = ls.MIN_PAIR * z["points"]
            rows.append([
                "%d|%s|%g" % (n, scan, ls.ZL[int(zi)]), n, scan,
                "%g" % ls.ZL[int(zi)], v["dn"], num(fr, 5),
                num((v["dn"] - 1) * fr, 4), num(v["dn"] * fr, 4),
                num((v["dn"] + 1) * fr, 4),
                num(a["per_ms_median"], 2) if a and a["paired_points"] >= ok else "",
                a["paired_points"] if a else 0,
                num(b["per_ms_median"], 2) if b and b["paired_points"] >= ok else "",
                b["paired_points"] if b else 0, z["points"]])
    man["files"].append(wcsv(
        "gradient_knee.csv",
        ["case", "ppc", "scan", "L_mm", "dn_frames", "frame_ms", "lead_dn_minus_1_ms",
         "lead_dn_ms", "lead_dn_plus_1_ms", "K_per_ms_over_dn_minus_1_to_dn",
         "n_paired_minus", "K_per_ms_over_dn_to_dn_plus_1", "n_paired_plus",
         "n_points"], rows))

    # ------------------------------------------------- 6  the gradient along a vector
    prof = json.load(open(os.path.join(A, "lead_profile.json")))
    rows = [[num(p["mm_lo"], 2), num(p["mm_hi"], 2), num(p["median"], 2),
             num(p["mean"], 2), p["n"]] for p in prof["pooled_distance"]]
    man["files"].append(wcsv(
        "gradient_profile.csv",
        ["mm_from_turnaround_lo", "mm_from_turnaround_hi", "median_K_per_ms",
         "mean_K_per_ms", "n_points"], rows))
    rows = []
    for k, cells in sorted(prof["by_case_fraction"].items()):
        L, V = k.split("|")
        for cell in cells:
            rows.append([L, V, num(cell["f_lo"], 2), num(cell["f_hi"], 2),
                         num(cell["median"], 2), cell["n"]])
    man["files"].append(wcsv(
        "gradient_profile_by_case.csv",
        ["L_mm", "V_mms", "frac_lo", "frac_hi", "median_K_per_ms", "n_points"], rows))

    # ------------------------------------------------------------ 6  the options
    opt = [("1", "as published", ls.sim_pub, meas, "published", "published"),
           ("2", "LT readings moved to 1.379 ms, HT left", ls.sim_pub, m_rec,
            "published", "recommended"),
           ("3", "every reading moved to 1.379 ms", ls.sim_pub, m_all,
            "published", "all_moved"),
           ("4", "LT only, at its own two leads", ls.sim_pub, m_lt0,
            "published", "lt_own_leads"),
           ("5", "LT only, moved to 1.379 ms", ls.sim_pub, m_lt,
            "published", "lt_common"),
           ("6", "LT only, saturated dropped, 1.379 ms", ls.sim_pub,
            ls.case_mean(lt, drop_sat=True, move_to=TARGET), "published",
            "lt_common_unsat"),
           ("7", "simulation at 1.379 ms, measurement published", sim_t, meas,
            "at_1379", "published"),
           ("8", "both at 1.379 ms", sim_t, m_all, "at_1379", "all_moved"),
           ("9", "both at 1.379 ms, LT only", sim_t, m_lt, "at_1379", "lt_common")]
    print("=" * 128)
    print("the case-wise comparison under each convention")
    rows = []
    for tag, label, sim, mm, ssrc, msrc in opt:
        s = ls.score(sim, mm, "%s  %s" % (tag, label))
        rows.append([tag, label, ssrc, msrc, num(s["rms"], 1), num(s["bias"], 1),
                     num(s["r"], 3), num(s["slope"], 3), num(s["r_hrt"], 3),
                     num(s["r_meas"], 3), num(s["spread"], 1), s["n"]])
    man["files"].append(wcsv(
        "options.csv",
        ["id", "convention", "simulation", "measurement", "rms_K", "bias_K", "r",
         "slope_sim_vs_meas", "r_hrt_sim", "r_hrt_meas", "spread_2mm_minus_6mm_K",
         "n_cases"], rows))

    # ------------------------------------------------------------ 7  the HRT fits
    print("")
    print("=" * 128)
    print("the HRT relation")
    fits = [ls.hrtfit(pub, "published, x = HRT (Figure 15b)", shift_axis=False),
            ls.hrtfit(pub, "published, x = HRT - its own lead"),
            ls.hrtfit(pub, "recommended (LT at 1.379, HT left), x = HRT",
                      move_to=TARGET, shift_axis=False, move_lt_only=True),
            ls.hrtfit(pub, "recommended (LT at 1.379, HT left), x = HRT - lead used",
                      move_to=TARGET, move_lt_only=True),
            ls.hrtfit(pub, "every reading at 1.379 ms, x = HRT", move_to=TARGET,
                      shift_axis=False),
            ls.hrtfit(pub, "every reading at 1.379 ms, x = HRT - 1.379",
                      move_to=TARGET),
            ls.hrtfit(lt, "LT only at 1.379 ms, x = HRT", move_to=TARGET,
                      shift_axis=False),
            ls.hrtfit(lt, "LT only at 1.379 ms, x = HRT - 1.379", move_to=TARGET),
            ls.hrtfit(lt, "LT only at 1.379, saturated dropped, x = HRT",
                      move_to=TARGET, drop_sat=True, shift_axis=False)]
    man["files"].append(wcsv(
        "hrt_fits.csv", ["fit", "a", "b", "c_ms", "r2", "rms_K", "n_readings"],
        [[f["tag"], num(f["a"], 1), num(f["b"], 4), num(f["c"], 5), num(f["r2"], 4),
          num(f["rms"], 2), f["n"]] for f in fits]))

    # the fit recommended for Figure 15b, repeated as its own tiny file so that the
    # curve can be drawn without re-fitting
    rec = [f for f in fits
           if f["tag"] == "recommended (LT at 1.379, HT left), x = HRT"][0]
    man["files"].append(wcsv(
        "hrt_fit_recommended.csv", ["parameter", "value", "unit"],
        [["a", num(rec["a"], 2), "degC"], ["b", num(rec["b"], 5), "-"],
         ["c", num(rec["c"], 6), "ms"], ["r2", num(rec["r2"], 4), "-"],
         ["rms", num(rec["rms"], 3), "degC"], ["n", rec["n"], "readings"],
         ["model", "T = a * x**-b * exp(-c/x)", "x = hrt_ms"]]))

    # ------------------------------------------------------------ 8  the manifest
    allp = np.array([r["lead"] for q in pub.values() for r in q])
    u, cc = np.unique(np.round(allp, 3), return_counts=True)
    la = np.array([np.mean([r["lead"] for r in q if 0.25 <= r["f"] <= 0.75])
                   for c, q in sorted(pub.items())])
    mv = np.array([meas[c] for c in sorted(pub)])
    man["built_from"] = {
        "readings_w9.csv": "viewer export, 4350 readings, the data of Figure 15a",
        "readings_lt_w9.csv": "viewer export, LT alone, with saturation flag",
        "measured_grid_w9.json": "the case means of the paper",
        "lead_measured.json": "preheat_lead.py, box-cache frame shift",
        "lead_profile.json": "lead_profile.py, the same along a bidirectional vector",
        "sim_points_timed.csv": "export_sim_endmodes.py timed",
        "sim_points_paper.csv": "the published simulated side, rows with rule == 1"}
    man["constants"] = {
        "frame_rate_hz": {"LT": 2175.0, "HT": 1209.0},
        "frame_ms": {k: round(v, 6) for k, v in ls.MS.items()},
        "dn_frames": {"%s|%s|%d" % k: v for k, v in sorted(ls.DN.items())},
        "target_lead_ms": round(TARGET, 6),
        "px_um": PX_UM, "box_px": 9, "box_um": 378,
        "emissivity": 0.350, "min_valid_pct": 80.0,
        "line_window": [6, 14], "central_half": [0.25, 0.75],
        "hatch_mm": ls.HATCH, "jump_mms": ls.VJ,
        "ppc": {str(k): {"P_W": v[0], "V_mms": v[1]} for k, v in ls.PPC.items()},
        "sim_region_um": {"width": 378, "depth": 189, "length": SIM_LEN_UM},
        "sim_offset_um": SIM_OFFSET_UM,
        "hrt_ms": {"uni": "(L/V + hypot(hatch, L)/vj) * 1000",
                   "bidi": "(2*dL/V + hatch/vj) * 1000"},
        "hrt_model": "T = a * x**-b * exp(-c/x)"}
    man["numbers"] = {
        "lead_share_pct": {"%.3f" % x: round(100.0 * n / len(allp), 1)
                           for x, n in zip(u, cc)},
        "lead_sd_ms": round(float(allp.std()), 4),
        "lead_range_per_case_ms": [round(float(la.min()), 4), round(float(la.max()), 4)],
        "r_lead_vs_measured": round(float(np.corrcoef(la, mv)[0, 1]), 4),
        "lt_share_pct": round(100.0 * float(np.mean(
            [r["src"] == "LT" for q in pub.values() for r in q])), 2),
        "frame_worth_K_per_ms_by_length": {str(k): round(v, 2)
                                           for k, v in ls.bylen.items()},
        "gradient_cases": len(gm),
        "gradient_measured_mean": round(float(gm.mean()), 2),
        "gradient_simulated_mean": round(float(gs.mean()), 2),
        "gradient_ratio_of_means": round(float(gs.mean() / gm.mean()), 3),
        "gradient_ratio_median": round(float(np.median(gs / gm)), 3),
        "gradient_r": round(float(np.corrcoef(gm, gs)[0, 1]), 3),
        "profile_negative_points": prof["negative_points"],
        "profile_points": prof["points"],
        "lt_saturated_pct": round(100.0 * float(np.mean(
            [r["sat"] for q in lt.values() for r in q])), 2),
        "readings": {"published": sum(len(q) for q in pub.values()),
                     "lt_common": sum(len(q) for q in lt.values())}}
    bound = {}
    for tag, reads, m in (("published", pub, None), ("all_at_1379", pub, TARGET),
                          ("lt_common", lt, TARGET)):
        nb = [r for q in reads.values() for r in q if r["scan"] == "bidi"]
        bad = [r for r in nb if r["hrt"] - (m or r["lead"]) <= 0]
        bound[tag] = {"bidi_readings": len(nb), "lead_exceeds_hrt": len(bad),
                      "pct": round(100.0 * len(bad) / len(nb), 2),
                      "in_central_half": sum(1 for r in bad
                                             if 0.25 <= r["f"] <= 0.75)}
    man["numbers"]["lead_exceeds_hrt"] = bound
    step = {}
    for m, v in lm["masters"].items():
        V = int([t for t in m.replace("_", " ").split()
                 if t.endswith("mms")][0][:-3])
        step.setdefault("%s|%d" % (v["config"], V), []).append(v["step_px"])
    man["numbers"]["inter_frame_step_px"] = {
        k: [round(min(q), 2), round(max(q), 2)] for k, q in sorted(step.items())}
    man["numbers"]["reach_px"] = {
        "cache_half_px": 12, "box_half_px": 4,
        "rule": "a shift of one frame is readable where step_px + 4 <= 12, which LT "
                "satisfies and HT does not"}

    # regenerate.py is the only script meant to be RUN in the bundle: it reads the
    # CSV files beside it and nothing else. The scripts that produced those CSV
    # files are not copied in - they live in analysis/ in this repository, and they
    # need the recordings, the box cache and the viewer to run.
    shutil.copy(os.path.join(HERE, "lead_regenerate.py"),
                os.path.join(OUT, "regenerate.py"))
    shutil.copy(os.path.join(HERE, "lead_handoff.md"),
                os.path.join(OUT, "HANDOFF.md"))
    man["sources_copied"] = ["regenerate.py", "HANDOFF.md"]
    with open(os.path.join(OUT, "manifest.json"), "w", encoding="utf-8",
              newline="\n") as fh:
        json.dump(man, fh, indent=1)
    print("")
    print("wrote %s" % OUT)
    for f in man["files"]:
        print("  %-32s %6d rows  %8d B" % (f["file"], f["rows"], f["bytes"]))


if __name__ == "__main__":
    main()
