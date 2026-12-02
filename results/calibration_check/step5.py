"""Recover FLIR's own conversion from the counts / radiance / temperature triple.

311 HT was exported three ways at the same emissivity, so the chain
counts -> object radiance -> temperature can be read off directly, with no model. If the
emissivity enters as L_obj = L_app / eps, then eps * L_obj must be the same number at
every emissivity, and that is what is tested here against the 0.1 / 0.3 / 0.5 exports.
"""
import numpy as np, common as c

B = "311_P10_bidi_213W_700mms_HT_L4__0%s_emmisivity_07_distance%s"
CNT, RAD = B % (4, "_counts"), B % (4, "_radiance")
TD = {0.1: B % (1, "_temperature"), 0.3: B % (3, "_temperature"),
      0.4: B % (4, "_temperature"), 0.5: B % (5, "_temperature")}

fc, fr = c.frames(CNT), c.frames(RAD)
ids = set(fc) & set(fr)
for d in TD.values():
    ids &= set(c.frames(d))
ids = sorted(ids)
use = ids[len(ids) // 3:len(ids) // 3 + 6]
print("probing frames %s of %d" % (use, len(ids)))

C = np.concatenate([c.frame(fc[f])[1].ravel() for f in use])
R = np.concatenate([c.frame(fr[f])[1].ravel() for f in use])
T = {e: np.concatenate([c.frame(c.frames(d)[f])[1].ravel() for f in use])
     for e, d in TD.items()}

# counts -> radiance: one value per count?
o = np.argsort(C)
Cs, Rs = C[o], R[o]
edges = np.flatnonzero(np.diff(Cs)) + 1
groups = np.split(Rs, edges)
spread = np.array([g.max() - g.min() for g in groups])
ucnt = np.array([Cs[i] for i in np.r_[0, edges]])
print("\ncounts -> radiance: %d distinct counts, worst spread within one count %.3e"
      % (len(ucnt), spread.max()))
rad = np.array([g.mean() for g in groups])
# is it affine?
A = np.vstack([ucnt, np.ones_like(ucnt)]).T
sol, res, *_ = np.linalg.lstsq(A, rad, rcond=None)
pred = A @ sol
print("  affine fit  L = %.6e * counts + %.6e   max|resid| %.3e (%.2e relative)"
      % (sol[0], sol[1], np.abs(pred - rad).max(), np.abs((pred - rad) / rad).max()))
print("  radiance at the window edges: counts 2589 -> %.5f, 21845 -> %.5f"
      % (sol[0] * 2589 + sol[1], sol[0] * 21845 + sol[1]))

# radiance -> temperature at the export emissivity, as a measured table
e0 = 0.4
o = np.argsort(R)
Rs2, Ts2 = R[o], T[e0][o]
keep = np.r_[True, np.diff(Rs2) > 0]
Lk, Tk = Rs2[keep], Ts2[keep]
print("\nradiance -> temperature at eps %.1f: %d distinct radiances, %.2f..%.2f C"
      % (e0, Lk.size, Tk.min(), Tk.max()))


def t_of_L(L):
    out = np.interp(L, Lk, Tk, left=np.nan, right=np.nan)
    return out


def L_of_T(t):
    return np.interp(t, Tk, Lk, left=np.nan, right=np.nan)


# the test: eps * L_obj must not depend on eps
print("\neps * L_obj(eps) relative to its value at eps 0.4, over the pixels where every")
print("export is inside the measured radiance range:")
Ls = {e: L_of_T(T[e]) for e in TD}
m = np.ones(C.shape, bool)
for e in TD:
    m &= np.isfinite(Ls[e])
m &= C > 2589
print("  %d of %d px" % (m.sum(), m.size))
ref = 0.4 * Ls[0.4][m]
for e in sorted(TD):
    v = e * Ls[e][m] / ref
    print("  eps %.1f : ratio mean %.6f  sd %.2e  min %.6f  max %.6f"
          % (e, v.mean(), v.std(), v.min(), v.max()))
# what emissivity does each export actually behave as?
print("\nemissivity implied by each export, eps_eff = 0.4 * L_obj(0.4) / L_obj(eps):")
for e in sorted(TD):
    v = ref / Ls[e][m]
    print("  label %.2f -> %.5f +- %.5f  (median %.5f)"
          % (e, v.mean(), v.std(), np.median(v)))
