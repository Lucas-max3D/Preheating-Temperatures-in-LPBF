"""Energy balance for the adiabatic 213 W / 700 mm/s unidirectional reruns.

    python energy_check.py

Checks the thermal energy left in each _energy model against what the laser
should have put in. With every boundary adiabatic and no latent heat in the
material, the two have to agree:

    rho * c * V_total * (T_final - 300)  ==  alpha * P * t_on

Units are Abaqus mm-tonne-s-mJ throughout, so the event series' power is mW and
every energy here is mJ. Volumes come from the mesh in Job-1.inp - one
streaming pass per file, cached, because they are 40-124 MB on the share.

The final temperatures are measured values and are set in FINAL_K below; the
absorptivities are read from each .inp rather than assumed, because they are
not the same in all three.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import numpy as np

import io
import json
import os

ROOT = lpbf_paths.SIM_DIR
DIRS = {
    "Large":  r"Large\8subdivision_213W_700mms_uni_energy",
    "medium": r"medium\213W_700mms_uni_8subdiv_energy",
    "Small":  r"Small\213W_700mms_uni_8sub_test_energy",
}
OUT = os.path.join(os.environ.get("LOCALAPPDATA", "."), "FlirSimCache2", "inp")


def scan(size):
    cp = os.path.join(OUT, size + "_vol.json")
    if os.path.exists(cp):
        return json.load(io.open(cp, encoding="utf-8"))
    path = os.path.join(ROOT, DIRS[size], "Job-1.inp")
    parts = []
    cur = None
    mode = None
    with io.open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("*"):
                if line.startswith("**"):
                    continue
                low = line.split(",")[0].strip().lower()
                if low == "*part":
                    name = line.split("name=")[1].strip()
                    cur = {"name": name, "xs": set(), "ys": set(), "zs": set(),
                           "nodes": 0, "elems": 0}
                    parts.append(cur)
                    mode = None
                elif low == "*node":
                    mode = "node"
                elif low == "*element":
                    mode = "elem"
                elif low == "*end part":
                    mode = None
                    cur = None
                else:
                    mode = None
                continue
            if cur is None or mode is None:
                continue
            if mode == "node":
                f = line.split(",")
                if len(f) < 4:
                    continue
                cur["nodes"] += 1
                cur["xs"].add(round(float(f[1]), 7))
                cur["ys"].add(round(float(f[2]), 7))
                cur["zs"].add(round(float(f[3]), 7))
            elif mode == "elem":
                if line.strip():
                    cur["elems"] += 1
    out = []
    for p in parts:
        xs, ys, zs = sorted(p["xs"]), sorted(p["ys"]), sorted(p["zs"])
        box = (xs[-1]-xs[0]) * (ys[-1]-ys[0]) * (zs[-1]-zs[0])
        out.append({
            "name": p["name"], "nodes": p["nodes"], "elems": p["elems"],
            "nx": len(xs), "ny": len(ys), "nz": len(zs),
            "grid": len(xs)*len(ys)*len(zs),
            "x": [xs[0], xs[-1]], "y": [ys[0], ys[-1]], "z": [zs[0], zs[-1]],
            "box_mm3": box,
        })
    json.dump(out, io.open(cp, "w", encoding="utf-8"))
    return out


# ---------------------------------------------------- the balance itself

ROOT = lpbf_paths.SIM_DIR
FINAL_K = {
    "Large":  (r"Large\8subdivision_213W_700mms_uni_energy", 6.0, 432.6, 0.6),
    "medium": (r"medium\213W_700mms_uni_8subdiv_energy",     4.0, 411.7, 0.5),
    "Small":  (r"Small\213W_700mms_uni_8sub_test_energy",    2.0, 409.6, 0.5),
}
RHO = 4.42e-09          # tonne/mm3
CP = 5.46e+08           # mJ/(tonne K)
RHOC = RHO * CP         # mJ/(mm3 K)
T0 = 300.0

print("rho*c = %.6f mJ/(mm3 K)\n" % RHOC)

rows = []
for size, (rel, L, Tf, alpha) in FINAL_K.items():
    # --- laser on-time, straight from the trajectory file -------------------
    d = os.path.join(ROOT, rel)
    esl = [n for n in os.listdir(d) if n.startswith("ESL_") and n.endswith(".csv")]
    a = np.loadtxt(os.path.join(d, sorted(esl)[0]), delimiter=",")
    t, p = a[:, 0], a[:, 4]
    on = 0.0
    nlines = 0
    pw = set()
    for i in range(len(t) - 1):
        if p[i] > 0:
            on += t[i + 1] - t[i]
            nlines += 1
            pw.add(float(p[i]))
    P = max(pw)
    # --- volume ------------------------------------------------------------
    vol = json.load(io.open(os.path.join(OUT, size + "_vol.json"), encoding="utf-8"))
    V = sum(q["box_mm3"] for q in vol)
    # --- the two sides -----------------------------------------------------
    E_sys = RHOC * V * (Tf - T0)
    E_gross = P * on
    E_abs = alpha * E_gross
    rows.append((size, L, nlines, on, P, V, Tf, E_sys, E_gross, alpha, E_abs))

print("%-7s %-5s %-6s %-10s %-9s %-9s %-8s" %
      ("", "L mm", "lines", "t_on s", "P mW", "V mm3", "T_f K"))
for r in rows:
    print("%-7s %-5.0f %-6d %-10.6f %-9.0f %-9.2f %-8.1f" %
          (r[0], r[1], r[2], r[3], r[4], r[5], r[6]))

print()
print("%-7s %12s %12s %7s %12s %9s" %
      ("", "in system", "P*t_on", "alpha", "absorbed", "ratio"))
print("%-7s %12s %12s %7s %12s %9s" %
      ("", "mJ", "mJ", "", "mJ", "sys/abs"))
for size, L, nl, on, P, V, Tf, E_sys, E_gross, alpha, E_abs in rows:
    print("%-7s %12.1f %12.1f %7.2f %12.1f %8.1f%%" %
          (size, E_sys, E_gross, alpha, E_abs, 100.0 * E_sys / E_abs))

print()
print("what the balance implies for alpha, if energy is conserved exactly:")
for size, L, nl, on, P, V, Tf, E_sys, E_gross, alpha, E_abs in rows:
    print("   %-7s alpha = %.4f   (.inp says %.2f)" % (size, E_sys / E_gross, alpha))

# kept so the handoff can quote it without going back to the share
json.dump([{"size": r[0], "L_mm": r[1], "lines": r[2], "t_on_s": r[3],
            "P_mW": r[4], "V_mm3": r[5], "T_final_K": r[6],
            "E_system_mJ": r[7], "E_gross_mJ": r[8], "alpha": r[9],
            "E_absorbed_mJ": r[10],
            "ratio": r[7] / r[10]} for r in rows],
          io.open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               "analysis", "energy_balance.json"),
                  "w", encoding="utf-8"), indent=1)

print()
print("if alpha were 0.5 everywhere:")
for size, L, nl, on, P, V, Tf, E_sys, E_gross, alpha, E_abs in rows:
    e = 0.5 * E_gross
    print("   %-7s absorbed %10.1f mJ   system/absorbed %6.1f%%" %
          (size, e, 100.0 * E_sys / e))


if __name__ == "__main__":
    for size in DIRS:
        ps = scan(size)
        print("=" * 78)
        print(size)
        print("%-9s %9s %9s %-17s %-15s %-17s %10s %s"
              % ("part", "nodes", "nx*ny*nz", "x (mm)", "y (mm)", "z (mm)",
                 "vol mm3", "box?"))
        tot = 0.0
        for p in ps:
            ok = "yes" if p["grid"] == p["nodes"] else "NO"
            if ok == "yes":
                tot += p["box_mm3"]
            print("%-9s %9d %9d %-17s %-15s %-17s %10.5f %s"
                  % (p["name"], p["nodes"], p["grid"],
                     "%.3f..%.3f" % tuple(p["x"]),
                     "%.2f..%.2f" % tuple(p["y"]),
                     "%.4f..%.4f" % tuple(p["z"]),
                     p["box_mm3"], ok))
        print("total volume %.6f mm3" % tot)
        print()
