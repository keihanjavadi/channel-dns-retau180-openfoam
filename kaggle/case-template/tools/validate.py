#!/usr/bin/env python3
"""Validate the OpenFOAM smooth-channel run (Re_tau ~ 180) against the DNS of
Lee & Moser (2015, J. Fluid Mech. 774, 395-415), Re_tau = 182.

Usage (from the case folder, e.g. channel180/server):
    python3 ../validation/validate.py            # statistics from t >= 400
    python3 ../validation/validate.py --tstart 500

Reads  postProcessing/layerAverage/<latest>/layerAverage.xy
       postProcessing/tauBottom/*/surfaceFieldValue.dat, tauTop/...
       log.foamRun (pressure gradient), constant/physicalProperties (nu)
Writes validation/report.txt, validation/profiles.csv, validation/validation.png/.pdf
Prepared by Mana, 17 Dec 2026.
"""
import argparse, glob, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "reference")

ap = argparse.ArgumentParser()
ap.add_argument("--case", default=".")
ap.add_argument("--tstart", type=float, default=400.0, help="start of the averaging window")
ap.add_argument("--h", type=float, default=1.0, help="channel half-height")
ap.add_argument("--Ub", type=float, default=1.0, help="bulk velocity")
a = ap.parse_args()
case = os.path.abspath(a.case)
out = os.path.join(case, "validation"); os.makedirs(out, exist_ok=True)

def die(msg):
    sys.exit("ERROR: " + msg)

# ---- viscosity
pp = open(os.path.join(case, "constant/physicalProperties")).read()
m = re.search(r"^\s*nu\s+(?:\[[^\]]*\]\s*)?([0-9.eE+-]+)\s*;", pp, re.M)
if not m: die("could not read nu from constant/physicalProperties")
nu = float(m.group(1))

# ---- wall shear stress history (all restart folders)
def read_tau(name):
    t, tx = [], []
    for f in sorted(glob.glob(os.path.join(case, "postProcessing", name, "*", "surfaceFieldValue.dat"))):
        for line in open(f):
            if line.startswith("#") or not line.strip(): continue
            p = line.replace("(", " ").replace(")", " ").split()
            t.append(float(p[0])); tx.append(float(p[1]))
    if not t: die("no data in postProcessing/%s" % name)
    t, tx = np.array(t), np.array(tx)
    o = np.argsort(t, kind="stable"); t, tx = t[o], tx[o]
    keep = np.r_[t[1:] != t[:-1], True]           # drop duplicates from restarts
    return t[keep], np.abs(tx[keep])
tb, sb = read_tau("tauBottom")
tt, st = read_tau("tauTop")
win_b, win_t = tb >= a.tstart, tt >= a.tstart
if win_b.sum() < 10: die("fewer than 10 samples after tstart=%g; has averaging started?" % a.tstart)
tau_b, tau_t = sb[win_b].mean(), st[win_t].mean()
tau_w = 0.5 * (tau_b + tau_t)
ut = np.sqrt(tau_w)
Re_tau = ut * a.h / nu
T_plus = (tb[win_b][-1] - tb[win_b][0]) * ut**2 / nu

# statistical uncertainty of tau_w (batch means, 10 batches)
def batch_err(x, nb=10):
    n = len(x) // nb
    if n < 2: return np.nan
    b = x[: n * nb].reshape(nb, n).mean(1)
    return b.std(ddof=1) / np.sqrt(nb)
etau = 0.5 * np.hypot(batch_err(sb[win_b]), batch_err(st[win_t]))

# pressure gradient from the log (cross-check: u_tau^2 = h dp/dx)
dpdx = []
logf = os.path.join(case, "log.foamRun")
if os.path.exists(logf):
    time, cur = None, []
    for line in open(logf, errors="ignore"):
        if line.startswith("Time = "):
            if time is not None and cur and time >= a.tstart: dpdx.append(cur[-1])
            time = float(line.split("=")[1].strip().rstrip("s")); cur = []
        elif "pressure gradient =" in line:
            cur.append(float(line.rsplit("=", 1)[1]))
    if time is not None and cur and time >= a.tstart: dpdx.append(cur[-1])
ut_p = np.sqrt(np.mean(dpdx) * a.h) if dpdx else np.nan

# ---- averaged profiles (latest write)
dirs = glob.glob(os.path.join(case, "postProcessing/layerAverage/*/layerAverage.xy"))
if not dirs: die("no postProcessing/layerAverage output")
lf = max(dirs, key=lambda f: float(os.path.basename(os.path.dirname(f))))
cols = open(lf).readline().lstrip("#").split()
D = np.loadtxt(lf)
if D.ndim < 2 or "UMean_x" not in cols: die("%s has no UMean yet (averaging not started?)" % lf)
c = {k: D[:, i] for i, k in enumerate(cols)}
y = c["y"]
yp = y * ut / nu
Up = c["UMean_x"] / ut
urms, vrms, wrms = (np.sqrt(np.maximum(c["UPrime2Mean_" + k], 0)) / ut for k in ("xx", "yy", "zz"))
uvp = c["UPrime2Mean_xy"] / ut**2
dUdy = np.gradient(Up, yp)
total = dUdy - uvp                                      # should equal 1 - y/h
ideal = 1 - y / a.h

# ---- reference
M = np.loadtxt(os.path.join(REF, "LM_Channel_0180_mean_prof.dat"), comments="%")
F = np.loadtxt(os.path.join(REF, "LM_Channel_0180_vel_fluc_prof.dat"), comments="%")
L = dict(yd=M[:, 0], yp=M[:, 1], U=M[:, 2], uu=F[:, 2], vv=F[:, 3], ww=F[:, 4], uv=F[:, 5])
Re_LM = 182.088
_trap = getattr(np, "trapezoid", None) or np.trapz
Ub_LM = _trap(L["U"], L["yd"]) / (L["yd"][-1])      # U_b^+ of the reference
Cf_LM = 2 / Ub_LM**2
Re_b = a.Ub * 2 * a.h / nu
Cf = 2 * tau_w / a.Ub**2
Cf_dean = 0.073 * Re_b ** -0.25

def at(xq, x, f): return np.interp(xq, x, f)
inner = (yp > 1) & (yp < 0.9 * Re_tau)
dev = lambda mine, ref: 100 * (mine - ref) / ref
U_ref = at(yp, L["yp"], L["U"])
dU = dev(Up[inner], U_ref[inner])
def peak(yv, f):
    i = np.argmax(f); return f[i], yv[i]
pk = {}
for name, mine, ref in [("u_rms+", urms, np.sqrt(L["uu"])), ("v_rms+", vrms, np.sqrt(L["vv"])),
                        ("w_rms+", wrms, np.sqrt(L["ww"])), ("-u'v'+", -uvp, -L["uv"])]:
    pk[name] = (peak(yp, mine), peak(L["yp"], ref))
Uc, Uc_LM = Up[-1], L["U"][-1]
tot_err = np.max(np.abs(total[(y > 0.02) & (y < 0.95)] - ideal[(y > 0.02) & (y < 0.95)]))

# ---- report
rows = []
def row(q, mine, ref, tol, unit="%"):
    d = 100 * (mine - ref) / ref
    rows.append((q, mine, ref, d, tol, "pass" if abs(d) <= tol else "CHECK"))
row("Re_tau (vs Dean correlation for Re_b=%.0f)" % Re_b, Re_tau, np.sqrt(Cf_dean / 2) * Re_b / 2, 2.0)
row("Re_tau (vs Lee & Moser, Re_b may differ slightly)", Re_tau, Re_LM, 3.0)
row("C_f (vs Dean 1978)", Cf, Cf_dean, 4.0)
row("Centreline U+ (vs LM)", Uc, Uc_LM, 2.0)
for k, ((mv, my), (rv, ry)) in pk.items():
    row("peak %s (vs LM)" % k, mv, rv, 5.0)
lines = []
P = lines.append
P("Validation of the smooth-channel DNS against Lee & Moser (2015), Re_tau = 182")
P("case: %s" % case)
P("nu = %.6g, averaging window t >= %g: %d wall-shear samples, T+ = %.0f" % (nu, a.tstart, win_b.sum(), T_plus))
P("profile file: %s" % os.path.relpath(lf, case))
P("")
P("u_tau from wall shear   = %.5f  (bottom %.5f, top %.5f; stat. error of tau_w %.2f%%)" % (ut, np.sqrt(tau_b), np.sqrt(tau_t), 100 * etau / tau_w))
P("u_tau from dp/dx (log)  = %.5f  (difference %.2f%%)" % (ut_p, 100 * (ut_p - ut) / ut) if dpdx else "u_tau from dp/dx: log.foamRun not found")
P("top/bottom wall shear difference = %.2f%%  (should be ~0; a large value means statistics are not converged)" % (100 * (tau_t - tau_b) / tau_w))
P("")
P("%-52s %10s %10s %8s %6s  %s" % ("quantity", "OpenFOAM", "reference", "diff %", "tol %", ""))
for q, mv, rv, d, tol, s in rows:
    P("%-52s %10.4f %10.4f %+8.2f %6.1f  %s" % (q, mv, rv, d, tol, s))
P("")
P("Mean velocity U+ vs LM for 1 < y+ < %.0f: RMS deviation %.2f%%, max %.2f%% (suggested tolerance 2%%)" % (0.9 * Re_tau, np.sqrt(np.mean(dU**2)), np.max(np.abs(dU))))
for k, ((mv, my), (rv, ry)) in pk.items():
    P("peak %-7s at y+ = %5.1f (LM %5.1f)" % (k, my, ry))
P("Total shear stress dU+/dy+ - u'v'+ vs 1 - y/h: max deviation %.3f (should be < ~0.03 when converged)" % tot_err)
P("")
P("Tolerances are suggested targets for a second-order finite-volume DNS, not a standard. Small")
P("differences are expected from Re_tau (yours vs 182), grid and averaging time; state them in the paper.")
rep = "\n".join(lines)
open(os.path.join(out, "report.txt"), "w").write(rep + "\n")
print(rep)
np.savetxt(os.path.join(out, "profiles.csv"), np.c_[y, yp, Up, urms, vrms, wrms, uvp, total],
           delimiter=",", header="y,y+,U+,urms+,vrms+,wrms+,uv+,total_stress+", comments="")

# ---- figure
plt.rcParams.update({"font.size": 8.5, "font.family": "serif"})
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.6))
A = ax[0, 0]
A.semilogx(L["yp"][1:], L["U"][1:], "k-", lw=1, label="Lee & Moser (2015)")
A.semilogx(yp, Up, "o", ms=3, mfc="none", color="#B4532A", label="OpenFOAM")
yy = np.logspace(0, 2.4, 50)
A.semilogx(yy[yy < 12], yy[yy < 12], ":", color="0.5", lw=0.8)
A.semilogx(yy[yy > 20], np.log(yy[yy > 20]) / 0.41 + 5.2, ":", color="0.5", lw=0.8)
A.set_xlabel("$y^+$"); A.set_ylabel("$U^+$"); A.legend(frameon=False); A.set_title("(a) mean velocity", loc="left")
B = ax[0, 1]
for f, r, lab in [(urms, np.sqrt(L["uu"]), "$u'^+$"), (vrms, np.sqrt(L["vv"]), "$v'^+$"), (wrms, np.sqrt(L["ww"]), "$w'^+$")]:
    B.plot(L["yp"], r, "k-", lw=1); B.plot(yp, f, "o", ms=2.6, mfc="none", color="#B4532A")
    i = np.argmax(r); B.text(L["yp"][i] + 3, r[i] + 0.05, lab)
B.set_xlim(0, Re_tau); B.set_xlabel("$y^+$"); B.set_ylabel("rms$^+$"); B.set_title("(b) velocity fluctuations", loc="left")
C = ax[1, 0]
C.plot(L["yd"], -L["uv"], "k-", lw=1, label="$-\\overline{u'v'}^+$ LM")
C.plot(y, -uvp, "o", ms=2.6, mfc="none", color="#B4532A", label="$-\\overline{u'v'}^+$ OpenFOAM")
C.plot(y, total, "-", color="#B4532A", lw=0.8, label="total stress, OpenFOAM")
C.plot(y, ideal, "--", color="0.4", lw=0.8, label="$1-y/h$")
C.set_xlabel("$y/h$"); C.legend(frameon=False, fontsize=7); C.set_title("(c) shear stress", loc="left")
E = ax[1, 1]
E.plot(tb, sb, lw=0.5, color="#B4532A", label="bottom wall")
E.plot(tt, st, lw=0.5, color="0.35", label="top wall")
E.axhline(3 * nu * a.Ub / a.h, color="0.6", ls=":", lw=0.8, label="laminar")
E.axhline(Cf_dean / 2 * a.Ub**2, color="k", ls="--", lw=0.8, label="Dean (1978)")
E.axvspan(a.tstart, max(tb[-1], tt[-1]), color="#B4532A", alpha=0.07, label="averaging")
E.set_xlabel("$t\\,U_b/h$"); E.set_ylabel("$\\tau_w/\\rho$"); E.legend(frameon=False, fontsize=7); E.set_title("(d) wall shear history", loc="left")
for x in ax.flat:
    x.spines["top"].set_visible(False); x.spines["right"].set_visible(False)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(out, "validation." + ext), dpi=200)
print("\nWrote %s/report.txt, profiles.csv, validation.png, validation.pdf" % os.path.relpath(out, os.getcwd()))
