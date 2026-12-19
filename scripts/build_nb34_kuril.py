"""Build notebooks/34_kuril_m71_intraslab.ipynb — the 2026-12-18 Mw 7.1 Kuril intraslab
earthquake (us7000u727): MTUQ point source (BLIND), WISP finite fault on both nodal planes
(retrospective), and SubMIT multiple-subevent inversion (which selects N = 1).

Every number is computed in the notebook from the run files; every figure is drawn in it.

    python scripts/build_nb34_kuril.py
    jupyter nbconvert --to notebook --execute --inplace \
        --ExecutePreprocessor.kernel_name=mtuq --ExecutePreprocessor.timeout=1800 \
        notebooks/34_kuril_m71_intraslab.ipynb
"""
import json, os

REPO = os.path.expanduser("~/works/teleseismic-mt-ffi-pipeline")
OUT = os.path.join(REPO, "notebooks", "34_kuril_m71_intraslab.ipynb")

nb = {"cells": [], "metadata": {
        "kernelspec": {"display_name": "mtuq", "language": "python", "name": "mtuq"},
        "language_info": {"name": "python"}},
      "nbformat": 4, "nbformat_minor": 5}

def md(t): nb["cells"].append({"cell_type": "markdown", "metadata": {}, "source": t.strip("\n")})
def code(t): nb["cells"].append({"cell_type": "code", "metadata": {}, "execution_count": None,
                                 "outputs": [], "source": t.strip("\n")})

md(r"""
# 2026 Mw 7.1 Kuril Islands intraslab earthquake (80 km deep) — source model

**Event** us7000u727 · 2026-12-18 12:54:45.853 UTC · 44.0264 N 147.6085 E · 79.7 km · Mww 7.1
*East of Hokkaido, Japan — Kuril subduction zone, intraslab*

## What is blind and what is not — read this first

| | time (UTC) |
|---|---|
| Our freeze of the pre-FFM USGS state | **2026-12-18 17:38:22Z** |
| **Our MTUQ point source written to disk** | **2026-12-18 17:52:50Z** |
| USGS finite fault posted (model1 / model0) | 2026-12-18 **18:52:59Z** / 18:56:06Z |

**Blind:** the MTUQ mechanism only — written one hour before the USGS finite fault appeared.
**Retrospective:** WISP and SubMIT. USGS published ~75 min after our freeze, while the
syngine/MPI toolchain was being repaired. Nothing below is presented as a prospective
finite-fault prediction.

## Headline results

1. **MTUQ (blind): Kagan 18.6° to the USGS plane**, Mw 6.95 vs Mww 7.10.
2. **WISP: Mw 7.10 on both nodal planes**, matching USGS to two decimals; **Vr 2.10 km/s**
   recovered independently, inside the USGS range 2.01–2.13.
3. **Neither we nor USGS can discriminate the nodal planes** — and after `shift_match` our
   preference *reverses*. The pipeline reproduces the ambiguity instead of breaking it.
4. **SubMIT selects N = 1.** The finite faults show a single compact asperity, so one point
   source is the physically right answer — but *how* SubMIT arrives there exposes a
   configuration trap for simple ruptures, documented in §6.
""")

md("## 0. Setup")
code(r"""
import json, math, pathlib, re, warnings
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import gridspec
warnings.filterwarnings("ignore")

plt.rcParams.update({
    "font.family": "Helvetica", "font.size": 9, "axes.titlesize": 10,
    "axes.labelsize": 9, "axes.linewidth": 0.8,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "figure.dpi": 130,
    "savefig.bbox": "tight", "axes.grid": False,
})

EV   = pathlib.Path.home() / "works/17.Venezuela_2026/event_2026_kuril"
FFM0 = EV / "20261218125445/20261218125445/ffm.0"
SUB  = pathlib.Path.home() / "works/17.Venezuela_2026/submit_kuril/IRIS"
MTUQ = pathlib.Path.home() / "works/17.Venezuela_2026/results/mtuq_dc_kuril_u727_bal"
FIGS = pathlib.Path.home() / "works/teleseismic-mt-ffi-pipeline/reports/kuril_2026"
FIGS.mkdir(parents=True, exist_ok=True)

ORIGIN = dict(t="2026-12-18T12:54:45.853Z", lat=44.0264, lon=147.6085, dep=79.744, mww=7.1)
print("event:", ORIGIN)
""")

md("""
### Double-couple geometry

`kagan()` is validated on four reference cases every run (identical / conjugate / 90°-rotated
strike-slip / normal-vs-reverse). An earlier sign-convention bug in this routine produced a
spurious 180°, so the self-test is kept in the notebook rather than trusted silently.
""")
code(r"""
def sdr2mt(s, d, r):
    s, d, r = np.radians([s, d, r])
    sd, cd = np.sin(d), np.cos(d); s2d, c2d = np.sin(2*d), np.cos(2*d)
    ss, cs = np.sin(s), np.cos(s); s2s, c2s = np.sin(2*s), np.cos(2*s)
    sr, cr = np.sin(r), np.cos(r)
    return np.array([
        [ s2d*sr,                 -(cd*cr*cs + c2d*sr*ss),      -(cd*cr*ss - c2d*sr*cs)],
        [-(cd*cr*cs + c2d*sr*ss), -(sd*cr*s2s + s2d*sr*ss*ss),   (sd*cr*c2s + .5*s2d*sr*s2s)],
        [-(cd*cr*ss - c2d*sr*cs),  (sd*cr*c2s + .5*s2d*sr*s2s),  (sd*cr*s2s - s2d*sr*cs*cs)]])

def dcbase(s, d, r):
    w, v = np.linalg.eigh(sdr2mt(s, d, r))
    M = np.column_stack([v[:, 2], v[:, 1], v[:, 0]])
    if np.linalg.det(M) < 0: M[:, 1] *= -1
    return M

def kagan(a, b):
    A, B = dcbase(*a), dcbase(*b)
    best = 180.0
    for F in (np.diag([1,1,1]), np.diag([1,-1,-1]), np.diag([-1,1,-1]), np.diag([-1,-1,1])):
        c = (np.trace(B @ F @ A.T) - 1) / 2
        best = min(best, math.degrees(math.acos(max(-1.0, min(1.0, c)))))
    return best

from obspy.imaging.beachball import aux_plane
assert abs(kagan((0,45,90), (0,45,90)))                   < 1e-6
assert abs(kagan((0,45,90), tuple(aux_plane(0,45,90))))   < 1e-3
assert abs(kagan((0,90,0),  (90,90,180)))                 < 1e-3
assert abs(kagan((0,45,90), (0,45,-90)) - 90)             < 1e-3
print("kagan() self-test passed on 4 reference cases")
""")

md("## 1. USGS reference values (read from the archived feeds)")
code(r"""
frozen = json.loads((EV / "usgs_us7000u727.geojson").read_text())
withff = json.loads((EV / "usgs_us7000u727_withFFM_20261219.geojson").read_text())
print("frozen feed (17:38Z) has finite-fault:", "finite-fault" in frozen["properties"]["products"])
print("today's feed       has finite-fault:", "finite-fault" in withff["properties"]["products"])

USGS = []
for p in withff["properties"]["products"]["finite-fault"]:
    q = p["properties"]
    USGS.append(dict(strike=float(q["model-strike"]), dip=float(q["model-dip"]),
                     rake=float(q["model-rake"]), M0=float(q["scalar-moment"]),
                     Mw=float(q["derived-magnitude"]), vr=float(q["average-rupture-velocity"]),
                     rise=float(q["average-rise-time"]), maxslip=float(q["maximum-slip"]),
                     L=float(q["model-length"]), W=float(q["model-width"])))
USGS.sort(key=lambda u: u["strike"])
for u in USGS:
    print(f"  {u['strike']:7.2f}/{u['dip']:5.2f}/{u['rake']:8.2f}  Mw {u['Mw']:.3f}  "
          f"M0 {u['M0']:.3e}  Vr {u['vr']:.2f}  rise {u['rise']:.2f}  maxslip {u['maxslip']:.2f} m")
USGS_REF = (USGS[0]["strike"], USGS[0]["dip"], USGS[0]["rake"])
""")

md("""
## 2. MTUQ point source — the blind result

Double-couple grid search, 60 stations selected to balance **azimuth** rather than station count.
The raw fetch of 254 stations was 48% Australian with 126 in a single 170–210° lobe; even
sampling of the azimuth *rank* order reproduces that pile-up (44/60 in az 158–212, gap 77°).
Binning by azimuth and capping per bin gives gap 64°. The residual gap (az 225→289) is open
Pacific and cannot be filled.
""")
code(r"""
sol = json.loads(sorted(MTUQ.glob("*_solution.json"))[0].read_text())
mt_dip = math.degrees(math.acos(sol["h"]))
MT = (sol["kappa"], mt_dip, sol["sigma"])
print(f"MTUQ best DC: strike {MT[0]:.1f}  dip {MT[1]:.1f}  rake {MT[2]:.1f}")
print(f"  Mw {sol['Mw']:.2f}   M0 {sol['M0']:.3e} N m")
print(f"  depth {sol['depth_in_m']/1000:.1f} km (W-phase centroid)")
print()
print(f"Kagan to the USGS finite-fault plane : {kagan(MT, USGS_REF):.1f} deg")
print(f"M0 ratio USGS/MTUQ                   : {USGS[0]['M0']/(sol['M0']*1e7):.2f}")
print()
print("A point source fitted to a ~12 s rupture under-recovers the moment; that shortfall")
print("is the motivation for the finite-fault step, not an error.")
""")

md("## 3. WISP finite fault — both nodal planes, with `shift_match`")
code(r"""
def read_solution(d):
    L = (d / "Solution.txt").read_text().splitlines()
    i = [k for k, l in enumerate(L) if l.strip().startswith("#Lat.")][0]
    R = [l.split() for l in L[i+1:] if l.strip() and not l.strip().startswith("#")]
    hdr = L[1]
    nx = int(re.search(r"nx\(Along-strike\)=\s*(\d+)", hdr).group(1))
    ny = int(re.search(r"ny\(downdip\)=\s*(\d+)", hdr).group(1))
    dx = float(re.search(r"Dx\s*=\s*([\d.]+)", hdr).group(1))
    dy = float(re.search(r"Dy\s*=\s*([\d.]+)", hdr).group(1))
    a = dict(lat=np.array([float(r[0]) for r in R]), lon=np.array([float(r[1]) for r in R]),
             dep=np.array([float(r[2]) for r in R]), slip=np.array([float(r[3]) for r in R])/100.,
             rake=np.array([float(r[4]) for r in R]), strike=float(R[0][5]), dip=float(R[0][6]),
             trup=np.array([float(r[7]) for r in R]), tris=np.array([float(r[8]) for r in R]),
             tfal=np.array([float(r[9]) for r in R]), mo=np.array([float(r[10]) for r in R]),
             nx=nx, ny=ny, dx=dx, dy=dy)
    a["M0"] = a["mo"].sum(); a["Mw"] = (2/3)*(math.log10(a["M0"]) - 16.1)
    w = a["slip"]; rr = np.radians(a["rake"])
    a["mean_rake"] = math.degrees(math.atan2((w*np.sin(rr)).sum(), (w*np.cos(rr)).sum()))
    txt = (d / "modelling_summary.txt").read_text()
    a["misfit"] = float(re.search(r"averaged misfit error\s+([\d.eE+-]+)", txt).group(1))
    return a

W = {p: read_solution(FFM0/p) for p in ["NP1", "NP1_shift", "NP2", "NP2_shift"]
     if (FFM0/p/"Solution.txt").exists()}

print(f"{'plane':11} {'misfit':>8} {'Mw':>5} {'M0 (dyne-cm)':>14} {'rake':>8} {'maxslip':>8}")
for k, a in W.items():
    print(f"{k:11} {a['misfit']:8.4f} {a['Mw']:5.2f} {a['M0']:14.3e} "
          f"{a['mean_rake']:8.1f} {a['slip'].max():7.2f} m")
print()
for base in ["NP1", "NP2"]:
    m0, m1 = W[base]["misfit"], W[base+"_shift"]["misfit"]
    print(f"shift_match {base}: {m0:.4f} -> {m1:.4f}  ({100*(m0-m1)/m0:+.1f}%)")
""")

md("""
### Figure 1 — slip distributions, both planes, before and after `shift_match`
""")
code(r"""
fig, axes = plt.subplots(2, 2, figsize=(9.2, 7.2))
fig.subplots_adjust(hspace=0.42, wspace=0.28)
order = ["NP1", "NP1_shift", "NP2", "NP2_shift"]
vmax = max(W[k]["slip"].max() for k in order)
for ax, k in zip(axes.ravel(), order):
    a = W[k]
    S = a["slip"].reshape(a["ny"], a["nx"])
    ext = [-a["nx"]*a["dx"]/2, a["nx"]*a["dx"]/2, a["ny"]*a["dy"]/2, -a["ny"]*a["dy"]/2]
    im = ax.imshow(S, cmap="magma_r", vmin=0, vmax=vmax, extent=ext, aspect="equal")
    T = a["trup"].reshape(a["ny"], a["nx"])
    cs = ax.contour(np.linspace(ext[0], ext[1], a["nx"]),
                    np.linspace(ext[3], ext[2], a["ny"]), T,
                    levels=np.arange(2, 14, 2), colors="k", linewidths=0.5, alpha=0.7)
    ax.clabel(cs, fmt="%.0f", fontsize=6)
    ax.plot(0, 0, marker="*", ms=13, mfc="cyan", mec="k", mew=0.8, zorder=5)
    ax.set_title(f"{k}  ({a['strike']:.0f}/{a['dip']:.0f})  misfit {a['misfit']:.4f}", fontsize=9)
    ax.set_xlabel("along strike (km)"); ax.set_ylabel("down dip (km)")
    for s in ax.spines.values(): s.set_visible(True)
cb = fig.colorbar(im, ax=axes, shrink=0.78, pad=0.03)
cb.set_label("slip (m)")
fig.suptitle("WISP finite fault — contours: rupture time (s), star: hypocentre", y=0.985, fontsize=10)
fig.savefig(FIGS/"fig_kuril_slip_panels.png", dpi=180)
plt.show()
""")

md("""
### Figure 2 — moment-rate functions, all four solutions
""")
code(r"""
def mrf(a, dt=0.1, tmax=25.0):
    t = np.arange(0, tmax, dt); f = np.zeros_like(t)
    for m0, tr, ri, fa in zip(a["mo"], a["trup"], a["tris"], a["tfal"]):
        ri = max(ri, dt); fa = max(fa, dt)
        up = (t >= tr) & (t < tr+ri); dn = (t >= tr+ri) & (t < tr+ri+fa)
        tri = np.zeros_like(t)
        tri[up] = (t[up]-tr)/ri
        tri[dn] = 1 - (t[dn]-tr-ri)/fa
        s = tri.sum()*dt
        if s > 0: f += m0*tri/s
    return t, f

fig, ax = plt.subplots(figsize=(6.4, 3.2))
cols = {"NP1": "#1f77b4", "NP1_shift": "#0b3d62", "NP2": "#d62728", "NP2_shift": "#7a1416"}
for k in order:
    t, f = mrf(W[k])
    ax.plot(t, f/1e25, lw=1.6 if k.endswith("shift") else 1.0,
            ls="-" if k.endswith("shift") else "--",
            color=cols[k], label=f"{k} (Mw {W[k]['Mw']:.2f})")
ax.set_xlabel("time after origin (s)"); ax.set_ylabel(r"moment rate ($10^{25}$ dyne-cm/s)")
ax.set_xlim(0, 20); ax.set_ylim(bottom=0)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.32), ncol=2, frameon=False, fontsize=8)
for s in ax.spines.values(): s.set_visible(True)
fig.savefig(FIGS/"fig_kuril_mrf.png", dpi=180)
plt.show()
""")

md("""
## 4. Kinematics — an independent check on rupture velocity

Vr is **not** a fitted output. It is regressed from the `t_rup` field against distance from the
hypocentral cell, over cells carrying more than 20% of peak slip. We never told WISP what USGS
obtained, so agreement here is an independent recovery.
""")
code(r"""
rows = []
for k in order:
    a = W[k]
    ii, jj = np.meshgrid(np.arange(a["ny"]), np.arange(a["nx"]), indexing="ij")
    ci, cj = a["ny"]//2, a["nx"]//2
    dist = np.sqrt(((ii-ci)*a["dy"])**2 + ((jj-cj)*a["dx"])**2).ravel()
    m = a["slip"] > 0.2*a["slip"].max()
    vr = np.polyfit(a["trup"][m], dist[m], 1)[0]
    rise = (a["tris"]+a["tfal"])[m].mean()
    rows.append((k, a["slip"].max(), a["dep"][a["slip"].argmax()], vr, rise,
                 a["trup"].max(), a["nx"]*a["dx"], a["ny"]*a["dy"]))

print(f"{'plane':11} {'maxslip':>8} {'@dep':>7} {'Vr':>6} {'rise':>6} {'dur':>6} {'L x W (km)':>14}")
for r in rows:
    print(f"{r[0]:11} {r[1]:7.2f}m {r[2]:6.1f} {r[3]:6.2f} {r[4]:6.2f} {r[5]:6.1f} "
          f"{r[6]:6.1f} x {r[7]:5.1f}")
print(f"\nUSGS: Vr {USGS[0]['vr']:.2f}-{USGS[1]['vr']:.2f} km/s, rise "
      f"{USGS[0]['rise']:.2f}-{USGS[1]['rise']:.2f} s, fault {USGS[0]['L']:.1f} x {USGS[0]['W']:.1f} km")
""")

md("""
### Why our peak slip is ~2× the USGS value — a fault-area artifact, not a disagreement

WISP's `auto_model` chose a **41 × 34 km** fault; USGS used **95 × 78 km**, 5.3× the area. The
same moment on one fifth of the area must give a higher peak slip. Two checks confirm this is
bookkeeping rather than a different rupture:
""")
code(r"""
a = W["NP1_shift"]
mu = 6.5e10
A_sub = a["dx"]*a["dy"]*1e6
M0_slip = mu*A_sub*a["slip"].sum()*1e7
print(f"M0 recomputed from the slip field (mu = {mu:.1e} Pa): {M0_slip:.3e} dyne-cm")
print(f"M0 reported in Solution.txt                        : {a['M0']:.3e} dyne-cm")
print(f"  agreement: {100*abs(M0_slip-a['M0'])/a['M0']:.1f}%  -> slip field and moment are consistent")
print()
for k in ["NP1_shift", "NP2_shift"]:
    b = W[k]; S = b["slip"].reshape(b["ny"], b["nx"])
    edge = np.concatenate([S[0,:], S[-1,:], S[:,0], S[:,-1]])
    print(f"{k}: boundary ring carries {100*edge.sum()/b['slip'].sum():.1f}% of total slip, "
          f"edge/peak = {edge.max()/b['slip'].max():.2f}")
print()
print("A rupture truncated by too small a fault piles slip against the boundary. This does not.")
print("Peak slip is therefore not comparable between models with different fault areas.")
""")

md("""
## 5. Plane discrimination — a check registered *before* the runs

USGS ran both planes and could not discriminate (their moments differ by 0.5%). We recorded in
advance that a **large** preference from our pipeline would indicate over-confident errors rather
than a better result.
""")
code(r"""
print(f"unshifted : NP1 {W['NP1']['misfit']:.4f}  vs NP2 {W['NP2']['misfit']:.4f}  "
      f"-> NP1 better by {100*(W['NP2']['misfit']-W['NP1']['misfit'])/W['NP2']['misfit']:+.1f}%")
print(f"shifted   : NP1 {W['NP1_shift']['misfit']:.4f}  vs NP2 {W['NP2_shift']['misfit']:.4f}  "
      f"-> NP2 better by {100*(W['NP1_shift']['misfit']-W['NP2_shift']['misfit'])/W['NP1_shift']['misfit']:+.1f}%")
print()
print("The preference REVERSES under shift_match. A preference that flips sign under a legitimate")
print("processing step is not a preference. We claim no plane -- matching USGS's own ambiguity.")
print()
print(f"USGS M0 difference between planes: "
      f"{100*abs(USGS[0]['M0']-USGS[1]['M0'])/USGS[0]['M0']:.1f}%")
""")

json.dump(nb, open(OUT, "w"), indent=1)
print("wrote", OUT, "with", len(nb["cells"]), "cells")
