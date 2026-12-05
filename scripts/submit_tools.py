"""
submit_tools.py - read a SubMIT v3 run and put it next to WISP / USGS finite-fault models.

Readers follow the formats written by SubMIT v3 (github.com/jiazhe868/SubMIT, commit e0d4464):
  IRIS/lcurve.txt                      L-curve table + misfit components + selection lines
  IRIS/inv_<ev>_<N>sub/best_model_hybrid.dat
                                       "N <neq" then per subevent: misfit t x y T vr theta z
  IRIS/inv_<ev>_<N>sub/allsamples.dat  gated MCMC ensemble: misfit, then (t, x, y, T, z) per subevent
  IRIS/fwd_<ev>_<N>sub/fm.dat          "1e27 Mxx Mxy Mxz Myy Myz Mzz" per subevent, dyne-cm,
                                       x north, y east, z down
  x = km east, y = km north of the epicentre; t = centroid time after the origin (s);
  T = duration, the full width of the Gaussian moment-rate pulse at 10% of its peak.
SubMIT's own km -> degree conversion (fwd_SubMIT/plot_subevent_map_mpl.py) is used for maps:
  lon = evlo + x / (111.32 cos evla),  lat = evla + y / 110.574.
"""
import os
import re
import glob
import numpy as np

KM_PER_DEG_LAT = 110.574
KM_PER_DEG_LON_EQ = 111.32


# ----------------------------------------------------------------------------- SubMIT readers
def event_name(iris_dir):
    return open(os.path.join(iris_dir, "event_list.dat")).read().split()[0]


def read_lcurve(iris_dir):
    """Return (table rows as dicts, components rows as dicts, selected N, lowest-AIC N, raw text)."""
    txt = open(os.path.join(iris_dir, "lcurve.txt")).read()
    rows, comps = [], []
    for line in txt.splitlines():
        p = line.split()
        if len(p) >= 6 and p[0].isdigit():
            rows.append(dict(n=int(p[0]), misfit=float(p[1]),
                             reduction=None if p[2] == "-" else float(p[2]),
                             delta_aic=None if p[3] in ("bound", "-") else float(p[3]),
                             on_bound=(p[3] == "bound"), chains=int(p[4]), within1=int(p[5]),
                             islands=[float(v) for v in p[6].split(",")] if len(p) > 6 else []))
        if line.startswith("N=") and len(p) >= 9:
            comps.append(dict(n=int(p[0][2:]), penalized=float(p[1]), data=float(p[2]),
                              clvd=float(p[3]), stress=float(p[4]), worst_axis=float(p[5]),
                              p=float(p[6]), sh=float(p[7]), regional=float(p[8])))
    m = re.search(r"SUGGESTED.*:\s*(\d+)", txt)
    sel = int(m.group(1)) if m else None
    m = re.search(r"lowest AIC: N=(\d+)", txt)
    low = int(m.group(1)) if m else None
    return rows, comps, sel, low, txt


def read_best(iris_dir, n):
    """Best model of N subevents: array (N, 5) of t, x, y, T, z and its misfit."""
    ev = event_name(iris_dir)
    p = open(os.path.join(iris_dir, f"inv_{ev}_{n}sub", "best_model_hybrid.dat")).read().split()
    vals = [float(v) for v in p[2:]]
    sub = np.array(vals).reshape(n, 8)
    return sub[:, [1, 2, 3, 4, 7]], sub[0, 0]


def read_samples(iris_dir, n):
    """Gated MCMC ensemble written by posterior_summary (step 4, in the fwd_ folder of the selected
    N): misfit (n_samples,) and parameters (n_samples, N, 5) as t, x, y, T, z."""
    ev = event_name(iris_dir)
    for folder in (f"fwd_{ev}_{n}sub", f"inv_{ev}_{n}sub"):
        f = os.path.join(iris_dir, folder, "allsamples.dat")
        if os.path.exists(f):
            s = np.loadtxt(f, ndmin=2)
            return s[:, 0], s[:, 1:].reshape(len(s), n, 5)
    return None


def posterior_intervals(samples, lo=2.5, hi=97.5):
    """Percentile interval of every parameter of every subevent: arrays (N, 5) of low and high."""
    return np.percentile(samples, lo, axis=0), np.percentile(samples, hi, axis=0)


def read_results_table(path):
    """The 'Best model' table of SubMIT's RESULTS.md, as a list of dicts (strings kept as written),
    used to cross-check the values recomputed here from best_model_hybrid.dat and fm.dat."""
    rows, head = [], None
    for line in open(path):
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if cells[0] == "#":
            head = cells
        elif head and cells[0].startswith("E"):
            rows.append(dict(zip(head, cells)))
    return rows


def read_fm(iris_dir, n):
    """Moment tensors of the N subevents (N, 3, 3) in N m, NED (x north, y east, z down)."""
    ev = event_name(iris_dir)
    out = []
    for line in open(os.path.join(iris_dir, f"fwd_{ev}_{n}sub", "fm.dat")):
        p = line.split()
        if len(p) < 7:
            continue
        sc = float(p[0]) * 1e-7                       # dyne-cm -> N m
        xx, xy, xz, yy, yz, zz = (float(v) * sc for v in p[1:7])
        out.append(np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]))
    return np.array(out)


def par_value(path, key):
    for line in open(path):
        if line.split("=")[0].strip() == key:
            return line.split("=")[1].split("#")[0].strip()
    return None


def search_value(path, key):
    for line in open(path):
        p = line.split()
        if p and p[0] == key:
            return " ".join(p[1:])
    return None


# ----------------------------------------------------------------------------- moment tensors
def m0_of(m):
    """Scalar moment (N m) of a 3x3 tensor, M0 = sqrt(sum Mij^2 / 2)."""
    return float(np.sqrt(np.sum(m * m) / 2.0))


def mw_of(m0):
    """IASPEI Mw from M0 in N m (the USGS/WISP form). SubMIT's RESULTS.md uses Kanamori's
    2/3 log10(M0 dyne-cm) - 10.7, which is 0.033 higher for the same moment (mw_submit)."""
    return 2.0 / 3.0 * (np.log10(m0) - 9.1)


def mw_submit(m0):
    return 2.0 / 3.0 * np.log10(m0 * 1e7) - 10.7


def rtp_to_ned(mrr, mtt, mpp, mrt, mrp, mtp):
    """CMT (r up, t south, p east) -> NED (x north, y east, z down)."""
    return np.array([[mtt, -mtp, mrt], [-mtp, mpp, -mrp], [mrt, -mrp, mrr]])


def read_cmt(path):
    """USGS/WISP CMTSOLUTION-style file; tensor in dyne-cm -> N m, NED."""
    d = {}
    for line in open(path):
        if ":" in line:
            k, v = line.split(":", 1)
            d[k.strip()] = v.strip()
    c = [float(d[k]) * 1e-7 for k in ("Mrr", "Mtt", "Mpp", "Mrt", "Mrp", "Mtp")]
    return rtp_to_ned(*c), d


def kagan(m1, m2):
    """Kagan angle (deg) between two NED tensors, by pyrocko (the pipeline rule: no hand-rolled
    Kagan code)."""
    from pyrocko import moment_tensor as pmt
    return float(pmt.kagan_angle(pmt.MomentTensor(m=m1), pmt.MomentTensor(m=m2)))


def nodal_planes(m):
    """Both nodal planes (strike, dip, rake) of an NED tensor, by pyrocko."""
    from pyrocko import moment_tensor as pmt
    return [tuple(float(v) for v in sdr) for sdr in pmt.MomentTensor(m=m).both_strike_dip_rake()]


def dc_fraction(m):
    w = np.linalg.eigvalsh(m - np.trace(m) / 3 * np.eye(3))
    w = w[np.argsort(np.abs(w))]
    eps = -w[0] / abs(w[2]) if w[2] != 0 else 0.0
    return 1.0 - 2.0 * abs(eps)


# ----------------------------------------------------------------------------- moment rate
def gaussian_rate(t, tc, dur, m0):
    """SubMIT pulse: Gaussian, full width at 10% of the peak = dur, area = m0."""
    sig = dur / (2.0 * np.sqrt(2.0 * np.log(10.0)))
    return m0 / (np.sqrt(2 * np.pi) * sig) * np.exp(-0.5 * ((t - tc) / sig) ** 2)


def parse_mr(path):
    t, mr = [], []
    for line in open(path):
        p = line.split()
        if len(p) >= 2:
            try:
                t.append(float(p[0])); mr.append(float(p[1]))
            except ValueError:
                pass
    return np.array(t), np.array(mr)


def t_quantile(t, rate, q):
    c = np.cumsum(rate)
    c = c / c[-1]
    return float(np.interp(q, c, t))


# ----------------------------------------------------------------------------- geometry
def km_to_lonlat(x, y, evlo, evla):
    return (evlo + np.asarray(x) / (KM_PER_DEG_LON_EQ * np.cos(np.radians(evla))),
            evla + np.asarray(y) / KM_PER_DEG_LAT)


def lonlat_to_km(lon, lat, evlo, evla):
    return ((np.asarray(lon) - evlo) * KM_PER_DEG_LON_EQ * np.cos(np.radians(evla)),
            (np.asarray(lat) - evla) * KM_PER_DEG_LAT)


def read_wisp_solution(path):
    """WISP Solution.txt subfaults: lat lon depth slip rake strike dip trup tris tfal mo."""
    rows = []
    for line in open(path):
        p = line.split()
        if len(p) == 11:
            try:
                rows.append([float(v) for v in p])
            except ValueError:
                pass
    a = np.array(rows)
    return dict(lat=a[:, 0], lon=a[:, 1], dep=a[:, 2], slip=a[:, 3] / 100.0 if a[:, 3].max() > 20 else a[:, 3],
                rake=a[:, 4], trup=a[:, 7], tris=a[:, 8], tfal=a[:, 9], mo=a[:, 10] * 1e-7)


def read_fsp(path):
    """USGS FSP subfaults (all segments): lat lon x y z slip rake trup (rise) moment."""
    rows, meta = [], {}
    for line in open(path):
        if line.startswith("%"):
            m = re.search(r"LAT = ([-\d.]+)\s+LON = ([-\d.]+)\s+DEP = ([-\d.]+)", line)
            if m:
                meta["hypo"] = tuple(float(v) for v in m.groups())
            m = re.search(r"Mw = ([\d.]+)\s+Mo = ([\d.eE+]+)", line)
            if m:
                meta["Mw"], meta["Mo"] = float(m.group(1)), float(m.group(2))
            continue
        p = line.split()
        if len(p) >= 10:
            try:
                rows.append([float(v) for v in p[:11]])
            except ValueError:
                pass
    a = np.array(rows)
    return dict(lat=a[:, 0], lon=a[:, 1], dep=a[:, 4], slip=a[:, 5], rake=a[:, 6], trup=a[:, 7],
                rise=a[:, 8], mo=a[:, -1]), meta


# ----------------------------------------------------------------------------- rupture process
def wasp_stf(t, tris, tfal):
    """Slip-rate function of one WISP/WASP subfault (Ji et al. 2002; WISP's Solution.txt t_ris, t_fal):
    a half-cosine rise over tris, then a half-cosine fall over tfal, unit area. t from the rupture time."""
    t = np.asarray(t, float)
    out = np.zeros_like(t)
    up = (t >= 0) & (t < tris)
    dn = (t >= tris) & (t < tris + tfal)
    out[up] = (1 - np.cos(np.pi * t[up] / tris)) / (tris + tfal)
    out[dn] = (1 + np.cos(np.pi * (t[dn] - tris) / tfal)) / (tris + tfal)
    return out


def subfault_rates(t, trup, mo, tris, tfal, box=0.0):
    """Moment rate of every subfault on the uniform time axis t: array (n_subfaults, len(t)), N m/s.
    box > 0 reproduces WISP's own moment-rate function (neic-finitefault plot_graphic.py, STF.txt):
    each slip-rate pulse is convolved with a causal boxcar of box = max(Dx, Dy) / rupture_vel
    seconds, the time the rupture front takes to cross one subfault."""
    rates = np.array([m * wasp_stf(t - tr, a, b) for tr, m, a, b in zip(trup, mo, tris, tfal)])
    if box > 0:
        dt = t[1] - t[0]
        k = np.ones(max(1, int(round(box / dt)))) / max(1, int(round(box / dt)))
        rates = np.array([np.convolve(r, k)[:len(t)] for r in rates])
    return rates
