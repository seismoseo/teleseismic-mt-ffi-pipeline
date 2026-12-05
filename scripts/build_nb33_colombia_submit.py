"""Build notebooks/33_colombia_submit_subevents.ipynb: SubMIT v3 (Zhe Jia's Bayesian multiple-subevent
inversion, github.com/jiazhe868/SubMIT, commit e0d4464) applied to the 2026-08-10 Mw 7.4 Colombia
intermediate-depth earthquake (us6000tjl2), and compared with the results Zhe Jia reports for this
earthquake in the SubMIT README and PITFALLS D4, our WISP finite fault (nb30/nb31) and the USGS finite fault.

Every number in the notebook is computed in it from the files of the run
(~/works/17.Venezuela_2026/submit_colombia) and of the two finite faults; every figure is drawn in it.

    python scripts/build_nb33_colombia_submit.py          # writes the notebook (not executed)
    jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=seis \
        --ExecutePreprocessor.timeout=1800 notebooks/33_colombia_submit_subevents.ipynb
"""
import json
import os
import sys

REPO = os.path.expanduser("~/works/teleseismic-mt-ffi-pipeline")
OUT = os.path.join(REPO, "notebooks", "33_colombia_submit_subevents.ipynb")
# deviation runs (ROADMAP): their section is written only for the runs that have finished
RUPTURE_RUN = "wide box"   # SubMIT run drawn in section 11: passes all six checks with the fewest changes
DEVIATIONS = [
    ("wide box", os.path.expanduser("~/works/17.Venezuela_2026/submit_colombia_wide"),
     "SUBMIT_PRIOR_BUFFER=60: search box = aftershock extent +/-60 km instead of +/-30 km"),
    ("S6", os.path.expanduser("~/works/17.Venezuela_2026/submit_colombia_s6"),
     "wide box + the P records of the stations whose SH failed the SNR test"),
]

nb = {"cells": [], "metadata": {"kernelspec": {"display_name": "Seis", "language": "python", "name": "seis"},
                                "language_info": {"name": "python"}}, "nbformat": 4, "nbformat_minor": 5}


def md(t):
    nb["cells"].append({"cell_type": "markdown", "metadata": {}, "source": t.strip("\n")})


def code(t):
    nb["cells"].append({"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
                        "source": t.strip("\n")})


# ------------------------------------------------------------------------------------------ text
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nb33_text import RUPT_TEXT, TITLE, FINDINGS, S4_TEXT, S5_TEXT, CLOSING, DEV_TEXT  # noqa: E402

md(TITLE)
md(FINDINGS)

# ------------------------------------------------------------------------------------------ setup
md("""
## 0. Setup

Paths, the event, and the two time references. All times in this notebook are **seconds after the
USGS reviewed origin, 12:34:28.828 UTC**, the origin written into the SAC headers of the SubMIT run.
The two finite faults use other zero times, read here from their own files:

- WISP (nb30/nb31) was anchored at the W-phase centroid: its moment-rate function starts at the
  centroid time of `us6000tjl2_centroid_CMT`.
- USGS used its own relocated hypocentre and origin time, given in the `CMTSOLUTION` of its finite
  fault.
""")
code(r"""
import os, sys, re, glob, subprocess, warnings
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.collections import PatchCollection
from obspy import UTCDateTime
from IPython.display import Image, display, Markdown

HOME = os.path.expanduser('~')
REPO = f'{HOME}/works/teleseismic-mt-ffi-pipeline'
PROJ = f'{HOME}/works/17.Venezuela_2026'
RUN = f'{PROJ}/submit_colombia'                 # SubMIT run root: submit_env.sh, logs, IRIS/
IRIS = f'{RUN}/IRIS'
SUBMIT = f'{HOME}/works/SubMIT_v3'              # SubMIT v3 clone (not edited)
EVD = f'{PROJ}/event_2026_colombia'
WISP = f'{EVD}/20260810123502/ffm.0/NP1_shift'  # frozen WISP model of nb30/nb31 (226/72/33)
USGS = f'{EVD}/usgs_ffm'
FIG = f'{REPO}/reports/colombia_2026/submit'    # figures of this notebook, reused by the PDF report
os.makedirs(FIG, exist_ok=True)

sys.path.insert(0, f'{REPO}/scripts')
sys.path.insert(0, f'{HOME}/works/24.Slip_inversion/pipeline/notebooks')
import submit_tools as st
import nbfont, logging
nbfont.use_helvetica()
logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)
plt.rcParams.update({'figure.dpi': 110, 'savefig.dpi': 200, 'axes.spines.top': True,
                     'axes.spines.right': True, 'legend.framealpha': 1.0, 'legend.facecolor': 'white',
                     'legend.edgecolor': '0.6', 'font.size': 9})

# event = the origin in the SAC headers of the run (USGS reviewed solution)
ORIGIN = UTCDateTime('2026-08-10T12:34:28.828')
EVLA, EVLO, EVDP = 4.8601, -76.2558, 116.13
MWW = 7.4

def cmt_time(path):
    p = open(path).readline().split()
    return UTCDateTime(int(p[1]), int(p[2]), int(p[3]), int(p[4]), int(p[5]), float(p[6])), [float(v) for v in p[7:10]]

t_wcen, (WLA, WLO, WDP) = cmt_time(f'{EVD}/us6000tjl2_centroid_CMT')     # W-phase centroid
t_usgs, (ULA, ULO, UDP) = cmt_time(f'{USGS}/CMTSOLUTION')                 # USGS finite-fault hypocentre
DT_WISP = t_wcen - ORIGIN
DT_USGS = t_usgs - ORIGIN
print(f'W-phase centroid  {t_wcen}  {WLA} {WLO} {WDP} km  -> WISP time zero = origin + {DT_WISP:.3f} s')
print(f'USGS FFM origin   {t_usgs}  {ULA} {ULO} {UDP} km  -> USGS time zero = origin + {DT_USGS:.3f} s')

EV = st.event_name(IRIS)
print('SubMIT event folder:', EV)
""")

# ------------------------------------------------------------------------------------------ method
md("""
## 1. What SubMIT does, and how it differs from WISP

**SubMIT** (Zhe Jia; Jia et al. 2020, 2022, 2023) describes an earthquake as a few **point sources**
(subevents). Each subevent has a position (x east, y north, depth), a centroid time, a duration and
its own moment tensor. Its moment-rate function is a Gaussian pulse; the duration is the full width
of that pulse at 10% of its peak.

- A Markov-chain Monte Carlo search samples the positions, times and durations. For each sample, the
  moment tensors are found by damped least squares.
- The tensors are pulled towards two references:
  - their sum is pulled towards the W-phase tensor (`CMTscaling`);
  - each tensor is pulled towards the double couple of that total, with a 10° prior (`MechanismSigma`).
- With two or more subevents, the first one (E1) is fixed at the hypocentre.
- A causality cap applies: a later subevent cannot lie farther from E1 than the mean S velocity times
  the time since E1 began.
- Each run uses 16 Markov chains (one per MPI rank), in two islands of 8. Within an island, the
  chains are resampled towards the better ones; the islands search independently until the last
  resampling round.

The number of subevents N is chosen by the Akaike criterion:
- one more subevent must lower the misfit by about 5% to pay for its 10 parameters;
- every N within ΔAIC 2 of the lowest counts as tied, and the smallest tied N is chosen.

Data: teleseismic P (vertical) and SH (transverse) displacement at 40–90°, plus regional
three-component records. Each data type has its own frequency band and window (section 3).

**WISP** (the USGS finite-fault code; nb30) puts slip on one planar fault (226/72/33, 15 × 15
subfaults). It solves for the slip, rake, rupture time and rise time of every subfault. It fits
teleseismic P and SH body waves, and the fault plane is chosen in advance.

Neither model is a special case of the other.
- **SubMIT** fixes no fault plane. It lets the mechanism change between subevents. It returns
  uncertainties on where and when moment was released. But it sees the rupture only as a few
  pulses.
- **WISP** shows how slip is spread over one plane, but relies on that plane and on smoothing.

The useful comparison is where and when they place the moment.
""")

md("""
### 1.1 How the run was set up

- **Code:** SubMIT v3 cloned at the commit printed below. Nothing in it was edited.
- **Environment:** every difference from Zhe Jia's setup is a setting in `submit_env.sh`, printed
  below:
  - conda's gcc 15 needs `-fpermissive` for fk and `-no-pie` to link against SAC;
  - 16 ranks share 4 CPUs because of the shared-machine budget.
- **Data:** the README asks for Wilber (IRIS) downloads. The same set was built through FDSN
  (`scripts/fetch_submit_wilber.py`, in this repository):
  - teleseismic BH? from the README's networks at 40–90°;
  - regional HN?/HH?/BH? within 6.5°;
  - the README's time windows;
  - instrument responses written as SACPZ;
  - every rejected record is logged.

  Each SACPZ response was checked against its StationXML response (ROADMAP S0).
- **Defaults throughout:** SubMIT's own pipeline settings, i.e. step 1 (`prepare`) and then
  `./submit run`. Its step 2 builds its own depth grid, priors and windows from the catalogue
  magnitude and depth. Its step 3 calibrates on the 1-subevent model before the N ≥ 2 runs.
""")
code(r"""
commit = subprocess.run(['git', '-C', SUBMIT, 'log', '-1', '--format=%h  %ad  %s', '--date=short'],
                        capture_output=True, text=True).stdout.strip()
dirty = subprocess.run(['git', '-C', SUBMIT, 'status', '--porcelain', '--untracked-files=no'],
                       capture_output=True, text=True).stdout.strip()
print('SubMIT commit:', commit)
print('tracked files edited in the SubMIT clone:', dirty if dirty else 'none')
print()
print(open(f'{RUN}/submit_env.sh').read())
""")

# ------------------------------------------------------------------------------------------ data
md("""
## 2. Data

Step 1 (`./submit prepare`) removes instrument responses, rotates the records to radial, transverse
and vertical, and resamples to 1 sample/s. It then keeps a teleseismic station only if its signal
is at least 3 dB above the noise on **both** the vertical (P) and the transverse (SH) component:
50 s after against 50 s before the arrival (`programs/select/selectSNR.pl`). Step 2 and the
1-subevent calibration of step 3 screen further: amplitude outliers, reversed polarity, wrong gain.
They also balance the weights of P, SH and regional records.

The cell below reads the SNR decisions from the step-1 log. It also counts the stations that reached
the inversion of the selected N.
""")
code(r"""
log1 = open(f'{RUN}/step1_prepare.log').read().splitlines()
snr = {}
for i, line in enumerate(log1):
    m = re.match(r'(good z component|good t component|low SNR):\s+(\S+)\.(z|t) SNR=([-\d.]+)', line)
    if m:
        snr.setdefault(m.group(2), {})[m.group(3)] = float(m.group(4))
        if m.group(1) == 'low SNR':          # the transverse value follows on the next line
            m2 = re.match(r'\s+(\S+)\.t SNR=([-\d.]+)', log1[i + 1])
            if m2:
                snr[m2.group(1)]['t'] = float(m2.group(2))
snr = pd.DataFrame(snr).T.rename(columns={'z': 'P (Z) SNR dB', 't': 'SH (T) SNR dB'})
failed = snr[(snr['P (Z) SNR dB'] < 3) | (snr['SH (T) SNR dB'] < 3)]
sh_only = failed[failed['P (Z) SNR dB'] >= 3]
print(f'teleseismic station-locations tested: {len(snr)}; kept: {len(snr) - len(failed)}; removed: {len(failed)}')
print(f'removed although P passed (SH below 3 dB): {len(sh_only)}')
display(failed.round(1))
""")
code(r"""
def read_info(path):
    # stations.info lists every P station twice, as displacement (data/X.z) and velocity (data/vel_X.z)
    rows = [l.split() for l in open(path) if l.strip() and not os.path.basename(l.split()[0]).startswith('vel_')]
    return pd.DataFrame({'record': [r[0] for r in rows], 'gcarc': [float(r[1]) for r in rows],
                         'az': [float(r[2]) for r in rows]})

def az_gap(az):
    a = np.sort(np.asarray(az) % 360)
    return float(np.max(np.diff(np.r_[a, a[0] + 360])))

rows, comps, N_SEL, N_LOW, lctxt = st.read_lcurve(IRIS)
INV = f'{IRIS}/inv_{EV}_{N_SEL}sub'
FWD = f'{IRIS}/fwd_{EV}_{N_SEL}sub'
P_ = read_info(f'{INV}/stations.info'); SH_ = read_info(f'{INV}/stationsSH.info')
loc = [l.split() for l in open(f'{INV}/stationsloc.info') if l.strip()]
print(f'inversion of N = {N_SEL}: {len(P_)} P stations (each as displacement and velocity record; gap {az_gap(P_.az):.0f} deg), '
      f'{len(SH_)} SH stations (gap {az_gap(SH_.az):.0f} deg), {len(loc)} regional stations')
print('P distance range %.1f-%.1f deg' % (P_.gcarc.min(), P_.gcarc.max()))
w = open(f'{INV}/weights.dat').read().split() if os.path.exists(f'{INV}/weights.dat') else None
print('weights P, SH, regional (after the calibration):', st.par_value(f'{INV}/Par.file', 'weightP'),
      st.par_value(f'{INV}/Par.file', 'weightSH'), st.par_value(f'{INV}/Par.file', 'weightRayl'))
exc = f'{INV}/excluded_stations.txt'
if os.path.exists(exc):
    ex = []
    for l in open(exc):
        m = re.match(r'(.*?)\s*(data\S*/\S+)\s*(.*)', l.strip())
        if m:
            ex.append((m.group(1) or '-', m.group(2).split('/')[-1], m.group(3)))
    ex = pd.DataFrame(ex, columns=['screen', 'record', 'detail'])
    print(f'\nrecords removed by the screens of steps 2-3 (excluded_stations.txt): {len(ex)}')
    print(ex.groupby('screen').size().to_string())
    with pd.option_context('display.max_rows', 60, 'display.max_colwidth', 70):
        display(ex)
""")
code(r"""
png = f'{FWD}/stations.png'
if os.path.exists(png):
    display(Image(png, width=760))
""")
md("""
*SubMIT's own station map (`stations.png`, drawn by its step 4).*
""")

# ------------------------------------------------------------------------------------------ params
md("""
## 3. Every parameter of the selected inversion

Below are the two configuration files of the selected N, exactly as the run used them, after the
automatic changes of step 3:

- `Par.file` holds windows, filters, weights and damping.
- `search_par.file` holds the bounds of the search, the iterations and the causality cap.

These are the files written after the 1-subevent calibration, and after the centroid-range
doubling if that was triggered. The run log, below, says which automatic changes happened.
""")
code(r"""
def par_table(path):
    out = []
    for line in open(path):
        if '=' in line:
            k, rest = line.split('=', 1)
            v, _, c = rest.partition('#')
            out.append((k.strip(), v.strip(), c.strip()))
    return pd.DataFrame(out, columns=['parameter', 'value', 'comment (from the file)'])

with pd.option_context('display.max_rows', 100, 'display.max_colwidth', 90):
    display(par_table(f'{INV}/Par.file'))
sp = pd.DataFrame([l.split()[:2] for l in open(f'{INV}/search_par.file') if l.strip()],
                  columns=['search parameter', 'value'])
display(sp.set_index('search parameter').T)
""")
code(r"""
runlog = open(f'{RUN}/run_default.log', errors='replace').read()
keys = ('centroid range', 'calibrat', 're-running', 'inversion done', 'chains started', 'WARNING',
        'ERROR', 'FAILED', 'ABORTED', 'SUGGESTED', 'lowest AIC', 'extending', 'stuck')
for line in runlog.splitlines():
    if any(k in line for k in keys):
        print(re.sub(r'\x1b\[[0-9;]*m', '', line)[:220])
""")

# ------------------------------------------------------------------------------------------ S3
md("""
## 4. Did the run pass? (criteria fixed before running, ROADMAP S3)

Six checks, each computed from the run's files:

1. It completed with no named error in the log.
2. The 1-subevent centroid is not on the upper bound of its time range. If the first run ended there,
   step 3 doubles the range; this is Zhe Jia's fix D4, made for exactly this earthquake.
3. The best model of the selected N lies on no bound of the search. A model on a bound is a
   statement about the bound, not about the earthquake.
4. At least 8 of the 16 chains end within 2% of the best misfit.
5. The total moment of the selected model is within 0.1 Mw of Mww 7.4.
6. E1 sits at the hypocentre.
""")
code(r"""
best, best_mis = st.read_best(IRIS, N_SEL)          # (N, 5): t, x, y, T, z
fm = st.read_fm(IRIS, N_SEL)                        # (N, 3, 3) N m, NED
m0s = np.array([st.m0_of(m) for m in fm]); mtot = fm.sum(0)
M0_TOT = st.m0_of(mtot)
spar = {l.split()[0]: float(l.split()[1]) for l in open(f'{INV}/search_par.file') if l.strip()}
dz = float(st.par_value(f'{INV}/Par.file', 'depth_interval'))

def on_bound(v, lo, hi, frac=0.01):
    return (v - lo) < frac * (hi - lo) or (hi - v) < frac * (hi - lo)

names = ['centroid time', 'x east', 'y north', 'duration', 'depth']
bounds = [('cen_min', 'cen_max'), ('x_min', 'x_max'), ('y_min', 'y_max'), ('dura_min', 'dura_max'), ('z_min', 'z_max')]

def bound_hits(b_, sp_, n_):
    # every searched parameter within 1% of its range from a bound (plot_lcurve.py tests the time only)
    out = []
    for i, b in enumerate(b_):
        for j, (lo, hi) in enumerate(bounds):
            if i == 0 and n_ > 1 and j in (1, 2, 4):
                continue                             # E1 position is fixed, not searched
            if on_bound(b[j], sp_[lo], sp_[hi]):
                out.append(f'E{i+1} {names[j]} {b[j]:.2f} (range {sp_[lo]:g}..{sp_[hi]:g})')
    return out

hits = bound_hits(best, spar, N_SEL)

conv = open(f'{FWD}/convergence.txt').read()
n_chain = int(re.search(r'chains: (\d+)', conv).group(1))
n_2pct = int(re.search(r'within 2% of the global best: (\d+)', conv).group(1))
lc1 = [r for r in rows if r['n'] == 1][0]
errs = [l for l in runlog.splitlines() if re.search(r'ERROR|FAILED|ABORTED|still on the upper bound', l)]
e1 = best[0]
checks = [
    ('1 completed, no named error', 'no ERROR/FAILED/ABORTED line' if not errs else errs[0][:80], not errs),
    ('2 one-subevent centroid not on its bound', f"N=1 flagged on bound in lcurve.txt: {lc1['on_bound']}", not lc1['on_bound']),
    ('3 selected-N best model on no bound', '; '.join(hits) if hits else 'no parameter within 1% of a bound', not hits),
    ('4 >= 8 of 16 chains within 2%', f'{n_2pct} of {n_chain}', n_2pct >= 8),
    ('5 total Mw within 0.1 of 7.4', f'Mw {st.mw_of(M0_TOT):.2f} (IASPEI), {st.mw_submit(M0_TOT):.2f} (SubMIT)', abs(st.mw_of(M0_TOT) - MWW) <= 0.1),
    ('6 E1 at the hypocentre', f'x {e1[1]:.1f} km, y {e1[2]:.1f} km, depth {e1[4]:.1f} km (catalogue {EVDP} km, grid step {dz:g} km)',
     N_SEL == 1 or (abs(e1[1]) < 0.01 and abs(e1[2]) < 0.01 and abs(e1[4] - EVDP) <= dz)),
]
S3 = pd.DataFrame(checks, columns=['criterion', 'value', 'pass'])
with pd.option_context('display.max_colwidth', 120):
    display(S3)
print('S3 verdict:', 'PASS' if S3['pass'].all() else 'FAIL on ' + ', '.join(S3.loc[~S3['pass'], 'criterion']))

# the same bound test for the best model of every N (information: the L-curve compares these models)
allN = []
for r in rows:
    n = r['n']; bn, mn = st.read_best(IRIS, n)
    spn = {l.split()[0]: float(l.split()[1]) for l in open(f'{IRIS}/inv_{EV}_{n}sub/search_par.file') if l.strip()}
    allN.append((n, f'{mn:.4f}', '; '.join(bound_hits(bn, spn, n)) or '-'))
with pd.option_context('display.max_colwidth', 160):
    display(pd.DataFrame(allN, columns=['N', 'best misfit', 'parameters within 1% of a bound']).set_index('N'))
""")

# ------------------------------------------------------------------------------------------ L-curve
md("""
## 5. How many subevents: the L-curve

`lcurve.txt` holds the best misfit of every N, the misfit components, and the Akaike verdict. The
figure has two panels:

- **(a)** this run, with the best misfit of each island and the selected N.
- **(b)** the same curve divided by its 1-subevent misfit, next to Zhe Jia's L-curve for this
  earthquake (PITFALLS D4, the rerun after the range fix, seed 1).

His station set differs from ours, so the absolute misfits cannot be compared. Only the shape of the
curve can.
""")
code(r"""
display(Markdown('```\n' + lctxt.strip() + '\n```'))
""")
code(r"""
lc = pd.DataFrame(rows).set_index('n')
ZJ_D4 = pd.Series([1.955, 1.236, 1.190, 1.178, 1.186], index=[1, 2, 3, 4, 5])   # PITFALLS D4, seed 1
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.3))
a = ax[0]
for n, r in lc.iterrows():
    if r['islands']:
        a.plot([n] * len(r['islands']), r['islands'], 'o', mfc='none', mec='0.6', ms=4, zorder=1)
open_ = lc['on_bound']
a.plot(lc.index, lc['misfit'], '-', color='k', lw=1, zorder=2)
a.plot(lc.index[~open_], lc['misfit'][~open_], 'o', color='k', ms=6, zorder=3, label='best of all chains')
if open_.any():
    a.plot(lc.index[open_], lc['misfit'][open_], 'o', mfc='white', mec='k', ms=6, zorder=3, label='on a bound (cannot be selected)')
a.plot(N_SEL, lc.loc[N_SEL, 'misfit'], '*', color='#d7301f', ms=15, zorder=4, label=f'selected N = {N_SEL}')
a.plot([], [], 'o', mfc='none', mec='0.6', ms=4, label='island bests')
a.set_xlabel('Number of subevents'); a.set_ylabel('Penalized misfit')
a.set_title('(a) This run', loc='left')
a.legend(loc='lower left', bbox_to_anchor=(0, 1.08), ncol=2, fontsize=7.5)
a.set_xticks(lc.index)
b = ax[1]
b.plot(lc.index, lc['misfit'] / lc.loc[1, 'misfit'], 'o-', color='k', label='this run')
b.plot(ZJ_D4.index, ZJ_D4 / ZJ_D4[1], 's--', color='#2166ac', mfc='white', label='Z. Jia, PITFALLS D4 (seed 1)')
b.set_xlabel('Number of subevents'); b.set_ylabel('Misfit / misfit of N = 1')
b.set_title('(b) Shape of the L-curve', loc='left')
b.legend(loc='lower left', bbox_to_anchor=(0, 1.08), ncol=2, fontsize=7.5)
b.set_xticks(sorted(set(lc.index) | set(ZJ_D4.index)))
fig.tight_layout()
fig.savefig(f'{FIG}/fig_submit_lcurve.png', bbox_inches='tight')
plt.show()
""")

# ------------------------------------------------------------------------------------------ best model
md("""
## 6. The selected model

The table is recomputed here from `best_model_hybrid.dat` (times, positions, durations) and `fm.dat`
(moment tensors). It is then checked against the table in SubMIT's `RESULTS.md`.

The 95% intervals are the 2.5–97.5 percentiles of the gated ensemble (`allsamples.dat`): the samples
of every chain whose misfit lies within SubMIT's gate of the best. E1's position is fixed, so it has
no interval.

Moment magnitudes are given two ways:
- **IASPEI:** 2/3 (log10 M0 − 9.1), with M0 in N m. USGS and WISP use this.
- **SubMIT's own:** 2/3 log10 M0[dyne-cm] − 10.7. It is 0.033 higher for the same moment.
""")
code(r"""
samp = st.read_samples(IRIS, N_SEL)
lo, hi = st.posterior_intervals(samp[1]) if samp is not None else (None, None)
wpha, _ = st.read_cmt(f'{EVD}/us6000tjl2_cmt_CMT')        # W-phase Mww tensor (SubMIT's total-MT anchor)
from pyrocko import moment_tensor as pmt
WISP_DC = pmt.MomentTensor(strike=226, dip=72, rake=33).m()  # plane of the WISP model (nb30)

def fmt(v, l, h, d=1):
    return f'{v:.{d}f}' if l is None else f'{v:.{d}f} [{l:.{d}f}, {h:.{d}f}]'

tab = []
for i in range(N_SEL):
    t, x, y, T, z = best[i]
    L = (lambda j: None) if lo is None else (lambda j: (lo[i, j], hi[i, j]))
    fixed = (i == 0 and N_SEL > 1)
    planes = st.nodal_planes(fm[i])
    tab.append({'subevent': f'E{i+1}',
                'centroid time (s)': fmt(t, *(L(0) or (None, None))),
                'x east (km)': 'fixed 0' if fixed else fmt(x, *(L(1) or (None, None))),
                'y north (km)': 'fixed 0' if fixed else fmt(y, *(L(2) or (None, None))),
                'depth (km)': f'fixed {z:.1f}' if fixed else fmt(z, *(L(4) or (None, None))),
                'duration (s)': fmt(T, *(L(3) or (None, None))),
                'Mw IASPEI': f'{st.mw_of(m0s[i]):.2f}', 'Mw SubMIT': f'{st.mw_submit(m0s[i]):.2f}',
                'share of scalar M0': f'{m0s[i] / m0s.sum():.0%}',
                'nodal planes': ' ; '.join('%.0f/%.0f/%.0f' % p for p in planes),
                'DC fraction': f'{st.dc_fraction(fm[i]):.2f}',
                'Kagan to W-phase (deg)': f'{st.kagan(fm[i], wpha):.0f}',
                'Kagan to 226/72/33 (deg)': f'{st.kagan(fm[i], WISP_DC):.0f}'})
SUB = pd.DataFrame(tab).set_index('subevent')
with pd.option_context('display.max_colwidth', 40):
    display(SUB.T)
print(f'sum of the subevent tensors: M0 {M0_TOT:.3e} N m = Mw {st.mw_of(M0_TOT):.2f} (IASPEI) / '
      f'{st.mw_submit(M0_TOT):.2f} (SubMIT); W-phase M0 {st.m0_of(wpha):.3e} N m = Mw {st.mw_of(st.m0_of(wpha)):.2f}')
print(f'Kagan angle, summed tensor to W-phase: {st.kagan(mtot, wpha):.1f} deg; '
      f'scalar-moment sum / M0 of the summed tensor: {m0s.sum() / M0_TOT:.3f}')
# share of the TOTAL tensor carried by each subevent: projection M_i : M_tot / (M_tot : M_tot); the
# shares sum to exactly 1, unlike scalar moments when the mechanisms differ
PROJ = np.array([np.sum(m * mtot) for m in fm]) / np.sum(mtot * mtot)
print('share of the total tensor (projection): ' + ', '.join(f'E{i+1} {v:.0%}' for i, v in enumerate(PROJ)) +
      f' (sum {PROJ.sum():.3f})')
print(f'moment centroid time: {np.sum(PROJ * best[:, 0]):.1f} s (projection-weighted), '
      f'{np.sum(m0s * best[:, 0]) / m0s.sum():.1f} s (scalar-moment-weighted); W-phase centroid time {DT_WISP:.1f} s')
""")
code(r"""
# cross-check against SubMIT's own RESULTS.md
res = st.read_results_table(f'{IRIS}/figs_and_results/RESULTS.md')
bad = []
for i, r in enumerate(res):
    mine = dict(t=best[i, 0], x=best[i, 1], y=best[i, 2], T=best[i, 3], z=best[i, 4], mw=st.mw_submit(m0s[i]))
    theirs = dict(t=float(r['centroid (s)']), x=float(r['X east (km)']), y=float(r['Y north (km)']),
                  T=float(r['duration (s)']), z=float(r['depth (km)']), mw=float(r['Mw']))
    for k in mine:
        tol = 0.011 if k == 'mw' else 0.051
        if abs(mine[k] - theirs[k]) > tol:
            bad.append((f'E{i+1}', k, mine[k], theirs[k]))
print('RESULTS.md agrees with the values recomputed here' if not bad and len(res) == N_SEL
      else f'DISAGREEMENT: {bad}, rows {len(res)} vs N {N_SEL}')
""")
md("""
### Convergence of the chains (SubMIT's `convergence.txt`)

Split R-hat compares the halves of every chain with each other. A value of 1 means the chains agree;
above 1.1 they disagree. Zhe Jia's published Chile example has R-hat up to 1.35 with 31 of 32 chains
within 2%. R-hat is reported here, but it was not one of the pass criteria.
""")
code(r"""
print(conv)
""")

# ------------------------------------------------------------------------------------------ native figures
md("""
## 7. SubMIT's own figures

These figures are drawn by SubMIT's step 4 and only shown here, converted from its PDFs:
- its map, depth section and moment-rate functions (`subevents.png`);
- the P and SH waveform fits;
- the regional waveform fits.
""")
code(r"""
NAT = f'{FIG}/submit_native'; os.makedirs(NAT, exist_ok=True)
def pdf_page(pdf, page=1, name=None, r=110):
    out = f'{NAT}/{name or os.path.basename(pdf)[:-4]}_p{page}'
    subprocess.run(['pdftoppm', '-png', '-r', str(r), '-f', str(page), '-l', str(page), '-singlefile', pdf, out], check=True)
    return out + '.png'
display(Image(f'{FWD}/subevents.png', width=860))
""")
code(r"""
for f in ('fits_P.pdf', 'fits_SH.pdf', 'fits_rayl.pdf'):
    p = f'{FWD}/{f}'
    if os.path.exists(p):
        print(f)
        display(Image(pdf_page(p, 1), width=860))
""")

# ------------------------------------------------------------------------------------------ S4
md(S4_TEXT)
code(r"""
def az_dist(x, y):
    return float(np.degrees(np.arctan2(x, y)) % 360), float(np.hypot(x, y))

late = int(np.argmax(m0s[1:]) + 1) if N_SEL > 1 else 0          # largest subevent after E1
az_l, d_l = az_dist(best[late, 1], best[late, 2])
r1 = [r for r in rows if r['n'] == 1][0]
cmp4 = pd.DataFrame([
    ('selected N (ties)', f"{N_SEL} (lowest AIC: {N_LOW})", '2, tied with 3', '2', ''),
    ('1-subevent centroid time (s)', f"{st.read_best(IRIS, 1)[0][0, 0]:.1f}", '-', '49.5', ''),
    ('E1 centroid time (s)', f'{best[0, 0]:.1f}', '25.7', '28-31', ''),
    ('E1 duration (s)', f'{best[0, 3]:.1f}', '-', '24-27', ''),
    ('E1 depth (km)', f'{best[0, 4]:.1f}', '116 (hypocentre)', 'free (pre-D6)', ''),
    (f'largest later subevent (E{late+1}): time (s)', f'{best[late, 0]:.1f}', '49.9', '50', ''),
    (f'E{late+1}: distance and azimuth from E1', f'{d_l:.0f} km, az {az_l:.0f}', '34 km SSW', '41 km SW', ''),
    (f'E{late+1}: duration (s)', f'{best[late, 3]:.1f}', '-', '5', ''),
    ('Mw E1 / later (SubMIT formula)', ' / '.join(f'{st.mw_submit(v):.2f}' for v in m0s), '-', '7.34 / 7.31-7.32', ''),
    ('total Mw (SubMIT formula)', f'{st.mw_submit(M0_TOT):.2f}', '-', '7.45', ''),
], columns=['quantity', 'this run', 'Z. Jia, README v3 (32 ranks)', 'Z. Jia, PITFALLS D4 (16 ranks, 2 seeds)', 'note'])
display(cmp4.set_index('quantity').drop(columns='note'))
""")

# ------------------------------------------------------------------------------------------ S5
md(S5_TEXT)
code(r"""
# moment-rate functions on the reviewed-origin axis
tw, rw = st.parse_mr(f'{WISP}/STF.txt'); tw = tw + DT_WISP
tu, ru = st.parse_mr(f'{USGS}/moment_rate.mr'); tu = tu + DT_USGS
tt = np.arange(-5, 100, 0.05)
sub_rates = [st.gaussian_rate(tt, b[0], b[3], m) for b, m in zip(best, m0s)]
sm_rate = np.sum(sub_rates, axis=0)

def stats(t, r):
    m0 = np.trapezoid(r, t)
    return dict(M0=m0, Mw=st.mw_of(m0), tc=np.trapezoid(t * r, t) / m0,
                t05=st.t_quantile(t, r, .05), t50=st.t_quantile(t, r, .5), t95=st.t_quantile(t, r, .95),
                tpk=t[np.argmax(r)])
MR = pd.DataFrame({'SubMIT (sum of subevents)': stats(tt, sm_rate), 'WISP (nb30)': stats(tw, rw),
                   'USGS finite fault': stats(tu, ru)}).T
# the area of the SubMIT curve is the sum of the subevents' SCALAR moments; it exceeds the moment of
# their summed tensor (anchored to the W-phase) when their mechanisms differ
MR['T5-95 (s)'] = MR['t95'] - MR['t05']
disp = MR.copy(); disp['M0'] = disp['M0'].map('{:.3e}'.format)
display(disp.round(2).rename(columns={'M0': 'M0 (N m)', 'tc': 'centroid time (s)', 't05': 't5 (s)',
                                      't50': 't50 (s)', 't95': 't95 (s)', 'tpk': 'peak (s)'}))
print(f'W-phase centroid time: {DT_WISP:.1f} s after the origin')
for tcut in (30, 35, 40):
    fr = [np.trapezoid(r[t <= tcut], t[t <= tcut]) / np.trapezoid(r, t) for t, r in ((tt, sm_rate), (tw, rw), (tu, ru))]
    print(f'share of moment released by {tcut} s: SubMIT {fr[0]:.0%} (scalar) / '
          f'{np.sum(PROJ * [np.trapezoid(st.gaussian_rate(tt[tt <= tcut], b[0], b[3], 1.0), tt[tt <= tcut]) for b in best]):.0%} (projected), '
          f'WISP {fr[1]:.0%}, USGS {fr[2]:.0%}')
print(f'SubMIT: area of the moment-rate curve = sum of the scalar moments = {m0s.sum():.3e} N m, '
      f'{m0s.sum() / M0_TOT:.2f} x the moment of the summed tensor ({M0_TOT:.3e} N m): the mechanisms differ')

cols = plt.cm.viridis(np.linspace(0.1, 0.85, N_SEL))
fig, ax = plt.subplots(figsize=(8.6, 3.4))
ax.fill_between(tu, ru / 1e19, color='0.8', lw=0, label='USGS finite fault')
ax.plot(tw, rw / 1e19, color='#b2182b', lw=1.6, label='WISP finite fault (nb30)')
for i, r in enumerate(sub_rates):
    ax.plot(tt, r / 1e19, color=cols[i], lw=1, ls='--', label=f'SubMIT E{i+1}')
    if lo is not None:
        ypk = r.max() / 1e19
        ax.errorbar(best[i, 0], ypk, xerr=[[best[i, 0] - lo[i, 0]], [hi[i, 0] - best[i, 0]]],
                    fmt='o', color=cols[i], ms=4, capsize=3, lw=1)
ax.plot(tt, sm_rate / 1e19, color='k', lw=1.8, label='SubMIT sum')
ax.axvline(DT_WISP, color='0.4', lw=0.8, ls=':', label='W-phase centroid time')
ax.plot([25.7, 49.9], [0, 0], '^', color='#2166ac', ms=8, clip_on=False, zorder=5,
        label='Z. Jia v3 centroids (README)')
ax.set_xlim(-5, 95); ax.set_ylim(0, None)
ax.set_xlabel('Time after the origin, 12:34:28.83 UTC (s)'); ax.set_ylabel(r'Moment rate ($10^{19}$ N m/s)')
ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1.0), fontsize=7.5)
fig.tight_layout(); fig.savefig(f'{FIG}/fig_submit_moment_rate.png', bbox_inches='tight')
plt.show()
""")
md("""
**Map.** Both finite-fault models are drawn as their subfault patches, projected to the surface.
The SubMIT subevents are overlaid on each, with 95% bars in x and y. Every subevent is labelled.
A subevent whose position is fixed (E1) has no bars.

Symbols:
- star: the reviewed epicentre, which is SubMIT's E1;
- diamond: the W-phase centroid, where the WISP fault is anchored;
- inverted triangle: the USGS finite-fault hypocentre.

The map uses SubMIT's own km-to-degree conversion.
""")
code(r"""
import pygmt, tempfile
w = st.read_wisp_solution(f'{WISP}/Solution.txt')
u, umeta = st.read_fsp(f'{USGS}/complete_inversion.fsp')
hdr = open(f'{WISP}/Solution.txt').read()
WDX, WDY = [float(v) for v in re.search(r'Dx =\s*([\d.]+)km.*Dy =\s*([\d.]+)km', hdr).groups()]
fsp = open(f'{USGS}/complete_inversion.fsp').read()
UDX, UDZ = [float(v) for v in re.search(r'Dx = ([\d.]+) km\s+Dz = ([\d.]+) km', fsp).groups()]
STRIKE, DIP = 225.57, 71.78        # both models use the W-phase plane (Solution.txt and the FSP header)
w['dx'], w['dy'], u['dx'], u['dy'] = WDX, WDY, UDX, UDZ

def patch_polys(d):
    # surface projection of each patch, centred on its listed point
    us = np.array([np.sin(np.radians(STRIKE)), np.cos(np.radians(STRIKE))])
    ud = np.array([np.sin(np.radians(STRIKE + 90)), np.cos(np.radians(STRIKE + 90))]) * np.cos(np.radians(DIP))
    polys = []
    for lon, lat in zip(d['lon'], d['lat']):
        cx, cy = st.lonlat_to_km(lon, lat, EVLO, EVLA)
        cs = [np.array([cx, cy]) + a * d['dx'] / 2 * us + b * d['dy'] / 2 * ud for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        polys.append(np.array([st.km_to_lonlat(c[0], c[1], EVLO, EVLA) for c in cs]))
    return polys

def write_polys(polys, z, path):
    with open(path, 'w') as f:
        for p, v in zip(polys, z):
            f.write(f'> -Z{v:.4f}\n'); np.savetxt(f, p, fmt='%.5f')

sx, sy = st.km_to_lonlat(best[:, 1], best[:, 2], EVLO, EVLA)

def label_dirs(px, py):
    # unit vector pointing away from the nearest other point (labels of close subevents do not collide)
    px, py = np.asarray(px, float), np.asarray(py, float); out = []
    for i in range(len(px)):
        d = [(np.hypot(px[i] - px[j], py[i] - py[j]), j) for j in range(len(px)) if j != i]
        if not d:
            out.append((0.7, 0.7)); continue
        j = min(d)[1]; v = np.array([px[i] - px[j], py[i] - py[j]])
        v = v / np.linalg.norm(v) if np.linalg.norm(v) > 0 else np.array([0.7, 0.7])
        out.append((v[0], v[1]))
    return out
tmp = tempfile.mkdtemp()
fig = pygmt.Figure()
REG = [-77.2, -75.5, 3.9, 5.4]
with pygmt.config(MAP_FRAME_TYPE='plain', FORMAT_GEO_MAP='ddd.xx', FONT='9p,Helvetica', FONT_TITLE='10p,Helvetica'):
    for k, (d, name) in enumerate([(w, 'WISP slip (nb30)'), (u, 'USGS slip')]):
        if k:
            fig.shift_origin(xshift='8.6c')
        fig.basemap(region=REG, projection='M7.4c', frame=[('WSne' if k == 0 else 'wSne') + f'+t{name}', 'xa0.5f0.1', 'ya0.5f0.1'])
        fig.coast(shorelines='0.4p,gray50', borders='1/0.4p,gray60', land='gray97', water='white')
        cpt = f'{tmp}/slip{k}.cpt'
        pygmt.makecpt(cmap='hot', series=[0, float(d['slip'].max())], reverse=True, output=cpt)
        pf = f'{tmp}/poly{k}.txt'
        o = np.argsort(d['slip'])
        write_polys([patch_polys(d)[i] for i in o], d['slip'][o], pf)
        fig.plot(data=pf, cmap=cpt, fill='+z', close=True, pen='0.1p,gray70')
        fig.colorbar(cmap=cpt, frame=['xaf+lSlip (m)'], position='JBC+w5.5c/0.22c+o0/0.8c+h')
        for i in range(N_SEL):
            if lo is not None and not (i == 0 and N_SEL > 1):
                xl, yl = st.km_to_lonlat(np.array([lo[i, 1], hi[i, 1]]), np.array([lo[i, 2], hi[i, 2]]), EVLO, EVLA)
                fig.plot(x=[xl[0], xl[1]], y=[sy[i], sy[i]], pen='1p,black')
                fig.plot(x=[sx[i], sx[i]], y=[yl[0], yl[1]], pen='1p,black')
            fig.plot(x=[sx[i]], y=[sy[i]], style=f'c{0.18 + 0.12 * (st.mw_of(m0s[i]) - 6.5):.2f}c',
                     fill='#3182bd', pen='0.8p,black')
            ux_, uy_ = label_dirs(best[:, 1], best[:, 2])[i]
            fig.text(x=sx[i], y=sy[i], text=f'E{i+1}', offset=f'{0.45 * ux_:.2f}c/{0.45 * uy_:.2f}c',
                     font='9p,Helvetica-Bold,black', justify='CM', fill='white@30')
        bx = np.array([spar['x_min'], spar['x_max'], spar['x_max'], spar['x_min'], spar['x_min']])
        by = np.array([spar['y_min'], spar['y_min'], spar['y_max'], spar['y_max'], spar['y_min']])
        blo, bla = st.km_to_lonlat(bx, by, EVLO, EVLA)
        fig.plot(x=blo, y=bla, pen='1p,#3182bd,--')
        fig.plot(x=[EVLO], y=[EVLA], style='a0.42c', fill='yellow', pen='0.6p,black')
        fig.plot(x=[WLO], y=[WLA], style='d0.32c', fill='cyan', pen='0.6p,black')
        fig.plot(x=[ULO], y=[ULA], style='i0.32c', fill='white', pen='0.6p,black')
        fig.basemap(map_scale=f'jBL+w25k+o0.3c/0.35c+c{EVLA}')
    # legend to the right of the second panel
    leg = f'{tmp}/legend.txt'
    open(leg, 'w').write('S 0.25c a 0.36c yellow 0.6p,black 0.55c Epicentre (E1)\n'
                         'S 0.25c d 0.28c cyan 0.6p,black 0.55c W-phase centroid\n'
                         'S 0.25c i 0.28c white 0.6p,black 0.55c USGS FFM hypocentre\n'
                         'S 0.25c c 0.28c #3182bd 0.8p,black 0.55c SubMIT subevent, 95% bars\n'
                         'S 0.25c - 0.5c - 1p,#3182bd,-- 0.55c SubMIT search box (x, y)\n')
    fig.legend(spec=leg, position='JMR+jML+o0.3c/0c+w5.4c', box='+gwhite+p0.5p,gray60')
fig.savefig(f'{FIG}/fig_submit_map.png', dpi=200)
fig.show(width=900)
""")
md("""
**Depth section along strike.** The patches of both models and the subevents are projected onto the
strike of the W-phase plane, 226°. The horizontal axis is the distance along strike from the reviewed
epicentre, positive towards the south-west. Bars are 95% intervals: along strike they come from the
projected x–y samples, in depth from the depth samples. The symbols are those of the map. The dashed
line marks the top of SubMIT's depth grid (`z_min`).
""")
code(r"""
us_ = np.array([np.sin(np.radians(STRIKE)), np.cos(np.radians(STRIKE))])
def along(x, y):
    return x * us_[0] + y * us_[1]
fig, ax = plt.subplots(1, 2, figsize=(9.2, 3.6), sharey=True)
for k, (d, name) in enumerate([(w, 'WISP slip (nb30)'), (u, 'USGS slip')]):
    a = ax[k]
    cx, cy = st.lonlat_to_km(d['lon'], d['lat'], EVLO, EVLA)
    s = along(cx, cy); hz = d['dy'] / 2 * np.sin(np.radians(DIP))
    pc = PatchCollection([Rectangle((si - d['dx'] / 2, zi - hz), d['dx'], 2 * hz) for si, zi in zip(s, d['dep'])],
                         cmap='hot_r', edgecolor='none')
    pc.set_array(d['slip']); pc.set_clim(0, d['slip'].max()); a.add_collection(pc)
    cb = fig.colorbar(pc, ax=a, orientation='horizontal', pad=0.2, fraction=0.06, aspect=30); cb.set_label('Slip (m)')
    if samp is not None:
        ss = along(samp[1][:, :, 1], samp[1][:, :, 2])
    sdirs = label_dirs(along(best[:, 1], best[:, 2]) / 150.0, -best[:, 4] / 110.0)   # axes-scaled
    for i in range(N_SEL):
        si = along(best[i, 1], best[i, 2]); zi = best[i, 4]
        if samp is not None and not (i == 0 and N_SEL > 1):
            sl, sh = np.percentile(ss[:, i], [2.5, 97.5])
            a.errorbar(si, zi, xerr=[[si - sl], [sh - si]], yerr=[[zi - lo[i, 4]], [hi[i, 4] - zi]],
                       fmt='none', ecolor='k', lw=1, capsize=2)
        a.plot(si, zi, 'o', ms=7 + 6 * (st.mw_of(m0s[i]) - 6.5), mfc='#3182bd', mec='k', zorder=5)
        a.annotate(f'E{i+1}', (si, zi), xytext=(14 * sdirs[i][0], 14 * sdirs[i][1]), textcoords='offset points',
                   fontsize=9, fontweight='bold', ha='center', va='center')
    a.plot(0, EVDP, '*', ms=13, mfc='yellow', mec='k', zorder=6)
    wx, wy = st.lonlat_to_km(WLO, WLA, EVLO, EVLA); a.plot(along(wx, wy), WDP, 'D', ms=7, mfc='cyan', mec='k', zorder=6)
    ux, uy = st.lonlat_to_km(ULO, ULA, EVLO, EVLA); a.plot(along(ux, uy), UDP, 'v', ms=8, mfc='white', mec='k', zorder=6)
    a.set_title(name, loc='left'); a.set_xlabel('Distance along strike 226° from the epicentre (km)')
    a.set_xlim(-50, 100); a.set_ylim(spar['z_max'] + 5, spar['z_min'] - 6)
    a.axhline(spar['z_min'], color='#3182bd', ls='--', lw=0.8)
ax[0].set_ylabel('Depth (km)')
fig.tight_layout(); fig.savefig(f'{FIG}/fig_submit_section.png', bbox_inches='tight')
plt.show()
""")
code(r"""
# where the moment is, in numbers: moment-weighted centroids relative to the epicentre
def centroid_patches(d, mo):
    cx, cy = st.lonlat_to_km(d['lon'], d['lat'], EVLO, EVLA)
    m = mo / mo.sum()
    return np.sum(cx * m), np.sum(cy * m), np.sum(d['dep'] * m)
def asperity(d, mo, frac=0.5):
    k = d['slip'] >= frac * d['slip'].max()
    sub = {kk: (v[k] if hasattr(v, '__len__') and len(v) == len(k) else v) for kk, v in d.items()}
    return centroid_patches(sub, mo[k])
rowsC = []
cS = (np.sum(best[:, 1] * m0s) / m0s.sum(), np.sum(best[:, 2] * m0s) / m0s.sum(), np.sum(best[:, 4] * m0s) / m0s.sum())
rowsC.append(('SubMIT: moment-weighted centroid of the subevents', *cS))
rowsC.append((f'SubMIT: E{late+1} (largest later subevent)', best[late, 1], best[late, 2], best[late, 4]))
rowsC.append(('WISP: moment-weighted centroid', *centroid_patches(w, w['mo'])))
rowsC.append(('WISP: patches with slip >= 50% of peak', *asperity(w, w['mo'])))
rowsC.append(('USGS: moment-weighted centroid', *centroid_patches(u, u['mo'])))
rowsC.append(('USGS: patches with slip >= 50% of peak', *asperity(u, u['mo'])))
wx, wy = st.lonlat_to_km(WLO, WLA, EVLO, EVLA); rowsC.append(('W-phase centroid', wx, wy, WDP))
C = pd.DataFrame(rowsC, columns=['', 'x east (km)', 'y north (km)', 'depth (km)']).set_index('')
C['distance (km)'] = np.hypot(C['x east (km)'], C['y north (km)'])
C['azimuth (deg)'] = np.degrees(np.arctan2(C['x east (km)'], C['y north (km)'])) % 360
C['along strike 226 (km)'] = along(C['x east (km)'], C['y north (km)'])
display(C.round(1))
""")
md("""
**Mechanisms.** Each subevent's moment tensor is drawn next to two references: the W-phase tensor
(the anchor of SubMIT's total) and the double couple of the WISP plane, 226/72/33. Kagan angles are
computed with pyrocko.
""")
code(r"""
from obspy.imaging.beachball import beach
def ned_to_rtp(m):
    return [m[2, 2], m[0, 0], m[1, 1], m[0, 2], -m[1, 2], -m[0, 1]]
items = [('W-phase', wpha, '0.45'), ('SubMIT sum', mtot, 'k')] + \
        [(f'E{i+1}', fm[i], cols[i]) for i in range(N_SEL)] + [('226/72/33 (WISP)', WISP_DC, '#b2182b')]
fig, ax = plt.subplots(figsize=(1.35 * len(items), 2.3))
for k, (lab, m, c) in enumerate(items):
    mm = m / np.abs(m).max()
    ax.add_collection(beach(ned_to_rtp(mm), xy=(k, 0), width=0.8, facecolor=c, linewidth=0.8))
    ax.text(k, 0.5, lab, ha='center', va='bottom', fontsize=8.5)
    if lab != 'W-phase':
        ax.text(k, -0.5, f'{st.kagan(m, wpha):.0f}°', ha='center', va='top', fontsize=8.5)
ax.text(-0.55, -0.5, 'Kagan angle\nto W-phase:', ha='right', va='top', fontsize=8)
ax.set_xlim(-1.5, len(items) - 0.4); ax.set_ylim(-0.95, 1.05); ax.set_aspect('equal'); ax.axis('off')
fig.savefig(f'{FIG}/fig_submit_mechanisms.png', bbox_inches='tight')
plt.show()
""")

# ------------------------------------------------------------------------------------------ deviations
DEV_RUNS = [d for d in DEVIATIONS if os.path.exists(os.path.join(d[1], "IRIS", "figs_and_results", "RESULTS.md"))]
if DEV_RUNS:
    md(DEV_TEXT)
    code("DEV = " + repr([(lab, path.replace(os.path.expanduser("~"), "~"), what) for lab, path, what in DEV_RUNS]) + r"""
DEV = [(lab, os.path.expanduser(path), what) for lab, path, what in DEV]

def load_run(run):
    I = f'{run}/IRIS'
    rows_, comps_, nsel, nlow, txt = st.read_lcurve(I)
    ev = st.event_name(I); inv = f'{I}/inv_{ev}_{nsel}sub'
    b_, mis_ = st.read_best(I, nsel); f_ = st.read_fm(I, nsel)
    sp_ = {l.split()[0]: float(l.split()[1]) for l in open(f'{inv}/search_par.file') if l.strip()}
    smp = st.read_samples(I, nsel)
    conv_ = open(f'{I}/fwd_{ev}_{nsel}sub/convergence.txt').read()
    return dict(I=I, rows=rows_, nsel=nsel, nlow=nlow, txt=txt, best=b_, mis=mis_, fm=f_,
                m0=np.array([st.m0_of(m) for m in f_]), sp=sp_, samp=smp, inv=inv,
                P=read_info(f'{inv}/stations.info'), SH=read_info(f'{inv}/stationsSH.info'),
                n2=int(re.search(r'within 2% of the global best: (\d+)', conv_).group(1)),
                nch=int(re.search(r'chains: (\d+)', conv_).group(1)))

RUNS = {'default': dict(I=IRIS, rows=rows, nsel=N_SEL, nlow=N_LOW, txt=lctxt, best=best, mis=best_mis, fm=fm,
                        m0=m0s, sp=spar, samp=samp, inv=INV, P=P_, SH=SH_, n2=n_2pct, nch=n_chain)}
for lab, path, what in DEV:
    RUNS[lab] = load_run(path)
    print(f'{lab}: {what}')

tabs = []
for lab, R_ in RUNS.items():
    mt_ = R_['fm'].sum(0)
    R_['proj'] = np.array([np.sum(m * mt_) for m in R_['fm']]) / np.sum(mt_ * mt_)
    R_['by35'] = np.sum(R_['proj'] * [np.trapezoid(st.gaussian_rate(tt[tt <= 35], b[0], b[3], 1.0), tt[tt <= 35])
                                      for b in R_['best']])
    R_['tc'] = np.sum(R_['proj'] * R_['best'][:, 0])
    for i in range(R_['nsel']):
        t, x, y, T, z = R_['best'][i]; a_, d_ = az_dist(x, y)
        tabs.append({'run': lab, 'subevent': f'E{i+1}', 'N selected (lowest AIC)': f"{R_['nsel']} ({R_['nlow']})",
                     'centroid time (s)': round(t, 1), 'distance from E1 (km)': round(d_, 1), 'azimuth (deg)': round(a_),
                     'along strike 226 (km)': round(along(x, y), 1), 'depth (km)': round(z, 1),
                     'duration (s)': round(T, 1), 'Mw IASPEI': round(st.mw_of(R_['m0'][i]), 2),
                     'share of total tensor': f"{R_['proj'][i]:.0%}",
                     'Kagan to W-phase (deg)': round(st.kagan(R_['fm'][i], wpha))})
display(pd.DataFrame(tabs).set_index(['run', 'subevent']))
when = [(lab, f"{R_['by35']:.0%}", f"{R_['tc']:.1f}") for lab, R_ in RUNS.items()]
when += [('WISP (nb30)', f"{np.trapezoid(rw[tw <= 35], tw[tw <= 35]) / np.trapezoid(rw, tw):.0%}", f"{MR.loc['WISP (nb30)', 'tc']:.1f}"),
         ('USGS finite fault', f"{np.trapezoid(ru[tu <= 35], tu[tu <= 35]) / np.trapezoid(ru, tu):.0%}", f"{MR.loc['USGS finite fault', 'tc']:.1f}")]
display(pd.DataFrame(when, columns=['model', 'share of moment released by 35 s', 'moment centroid time (s)']).set_index('model'))
print('SubMIT runs: share and centroid time use the projection of each subevent tensor on the total; '
      f'W-phase centroid time {DT_WISP:.1f} s. High-slip patches (>= 50% of peak) along strike: '
      f"WISP {C.loc['WISP: patches with slip >= 50% of peak', 'along strike 226 (km)']:.1f} km, "
      f"USGS {C.loc['USGS: patches with slip >= 50% of peak', 'along strike 226 (km)']:.1f} km (section 9)")
summ_dev = []
for lab, R_ in RUNS.items():
    h = bound_hits(R_['best'], R_['sp'], R_['nsel'])
    summ_dev.append((lab, f"{len(R_['P'])} P (gap {az_gap(R_['P'].az):.0f}), {len(R_['SH'])} SH",
                     f"x {R_['sp']['x_min']:g}..{R_['sp']['x_max']:g}, y {R_['sp']['y_min']:g}..{R_['sp']['y_max']:g}",
                     ', '.join(f"{r['misfit']:.3f}" for r in R_['rows']), f"{R_['n2']} of {R_['nch']}",
                     f"{st.mw_of(st.m0_of(R_['fm'].sum(0))):.2f}", '; '.join(h) or 'none'))
with pd.option_context('display.max_colwidth', 120):
    display(pd.DataFrame(summ_dev, columns=['run', 'records', 'search box (km)', 'L-curve N = 1, 2, ...',
                                            'chains within 2%', 'total Mw', 'on a bound']).set_index('run'))
for lab, R_ in RUNS.items():
    if lab != 'default':
        display(Markdown(f'**{lab}**\n```\n' + R_['txt'].strip() + '\n```'))
""")
    md("""
**All runs on one map.** The plot uses km east and north of the epicentre. It shows:
- the subevents of every run, with 95% bars;
- the search box of every run;
- the patches of the WISP and USGS models with at least 50% of their peak slip.
""")
    code(r"""
fig, ax = plt.subplots(figsize=(7.4, 6.2))
for d, c, lab in [(w, '#b2182b', 'WISP slip >= 50% of peak'), (u, '0.45', 'USGS slip >= 50% of peak')]:
    k = d['slip'] >= 0.5 * d['slip'].max()
    cx, cy = st.lonlat_to_km(d['lon'][k], d['lat'][k], EVLO, EVLA)
    ax.plot(cx, cy, 's', ms=5, mfc=c, mec='none', alpha=0.45, label=lab)
mk = ['o', 's', 'D', '^']
pal = ['#08519c', '#e6550d', '#31a354', '#756bb1']
for k, (lab, R_) in enumerate(RUNS.items()):
    sp_ = R_['sp']
    ax.plot([sp_['x_min'], sp_['x_max'], sp_['x_max'], sp_['x_min'], sp_['x_min']],
            [sp_['y_min'], sp_['y_min'], sp_['y_max'], sp_['y_max'], sp_['y_min']], '--', color=pal[k], lw=1)
    b_ = R_['best']
    for i in range(R_['nsel']):
        if R_['samp'] is not None and not (i == 0 and R_['nsel'] > 1):
            l_, h_ = st.posterior_intervals(R_['samp'][1])
            ax.errorbar(b_[i, 1], b_[i, 2], xerr=[[b_[i, 1] - l_[i, 1]], [h_[i, 1] - b_[i, 1]]],
                        yerr=[[b_[i, 2] - l_[i, 2]], [h_[i, 2] - b_[i, 2]]], fmt='none', ecolor=pal[k], lw=1, capsize=2)
        ax.plot(b_[i, 1], b_[i, 2], mk[k], ms=8, mfc=pal[k], mec='k', label=f'{lab}: subevents and search box' if i == 0 else None)
        if i > 0:      # E1 of every run is at the epicentre (the star)
            ax.annotate(f'E{i+1}', (b_[i, 1], b_[i, 2]), xytext=[(7, 7), (7, -13), (-7, 7), (-7, -13)][k],
                        textcoords='offset points', fontsize=8, color=pal[k], ha='left' if k < 2 else 'right')
ax.plot(0, 0, '*', ms=15, mfc='yellow', mec='k', label='Epicentre (E1)')
ax.plot(*st.lonlat_to_km(WLO, WLA, EVLO, EVLA), 'D', ms=8, mfc='cyan', mec='k', label='W-phase centroid')
ax.set_aspect('equal'); ax.set_xlabel('East of the epicentre (km)'); ax.set_ylabel('North of the epicentre (km)')
ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=7.5)
fig.tight_layout(); fig.savefig(f'{FIG}/fig_submit_runs_map.png', bbox_inches='tight')
plt.show()

fig, ax = plt.subplots(figsize=(8.6, 3.2))
ax.fill_between(tu, ru / 1e19, color='0.8', lw=0, label='USGS finite fault')
ax.plot(tw, rw / 1e19, color='#b2182b', lw=1.4, label='WISP finite fault (nb30)')
for k, (lab, R_) in enumerate(RUNS.items()):
    r_ = np.sum([st.gaussian_rate(tt, b[0], b[3], m) for b, m in zip(R_['best'], R_['m0'])], axis=0)
    ax.plot(tt, r_ / 1e19, color=pal[k], lw=1.6, ls=['-', '--', '-.', ':'][k], label=f'SubMIT {lab}')
ax.set_xlim(-5, 95); ax.set_ylim(0, None)
ax.set_xlabel('Time after the origin, 12:34:28.83 UTC (s)'); ax.set_ylabel(r'Moment rate ($10^{19}$ N m/s)')
ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1.0), fontsize=7.5)
fig.tight_layout(); fig.savefig(f'{FIG}/fig_submit_runs_moment_rate.png', bbox_inches='tight')
plt.show()
""")

# ------------------------------------------------------------------------------------------ rupture process
md(RUPT_TEXT.format(run=RUPTURE_RUN if DEV_RUNS else 'default'))
code(f"RUPTURE_RUN = {RUPTURE_RUN!r}   # the SubMIT run drawn in this section\n" + r"""
# ---- the SubMIT run shown, and the finite faults rebuilt subfault by subfault
RR = RUNS.get(RUPTURE_RUN, RUNS['default']) if 'RUNS' in globals() else dict(
    I=IRIS, nsel=N_SEL, best=best, fm=fm, m0=m0s, samp=samp)
LAB_R = RUPTURE_RUN if 'RUNS' in globals() and RUPTURE_RUN in RUNS else 'default'
bR, mR, nR = RR['best'], RR['m0'], RR['nsel']
sampR = RR['samp'][1]
sR = along(bR[:, 1], bR[:, 2]); s_sR = along(sampR[:, :, 1], sampR[:, :, 2]); z_sR = sampR[:, :, 4]
ratesR = np.array([st.gaussian_rate(tt, b[0], b[3], m) for b, m in zip(bR, mR)])
dt_ = tt[1] - tt[0]

def subfault_dims(path):
    h = open(path).read()
    return [float(v) for v in re.search(r'Dx =\s*([\d.]+)km.*Dy =\s*([\d.]+)km', h).groups()]
import json
VR_WISP = json.load(open(f'{WISP}/segments_data.json'))['segments'][0]['rupture_vel']

def rebuild(path, vr, shift):
    d = st.read_wisp_solution(path)
    d['dx'], d['dy'] = subfault_dims(path)
    d['rates'] = st.subfault_rates(tt - shift, d['trup'], d['mo'], d['tris'], d['tfal'], max(d['dx'], d['dy']) / vr)
    cx, cy = st.lonlat_to_km(d['lon'], d['lat'], EVLO, EVLA)
    d['s'] = along(cx, cy); d['vr'] = vr
    return d

def check(d, mr_path, shift):
    tm, mm = st.parse_mr(mr_path); tm = tm + shift
    r = d['rates'].sum(0); ri = np.interp(tm, tt, r)
    return dict(cc=np.corrcoef(ri, mm)[0, 1], M0_ratio=np.trapezoid(r, tt) / np.trapezoid(mm, tm),
                max_diff_pct_of_peak=100 * np.abs(ri - mm).max() / mm.max())

wR = rebuild(f'{WISP}/Solution.txt', VR_WISP, DT_WISP)
chk = [dict(model='WISP (nb30)', rupture_vel=VR_WISP, **check(wR, f'{WISP}/STF.txt', DT_WISP))]
# the USGS files do not state the rupture velocity WISP's code uses for this spreading: test a few values
cand = {}
for vr in (1.5, 2.0, 2.5, 3.0):
    cand[vr] = rebuild(f'{USGS}/basic_inversion.param', vr, DT_USGS)
    chk.append(dict(model='USGS', rupture_vel=vr, **check(cand[vr], f'{USGS}/moment_rate.mr', DT_USGS)))
CHK = pd.DataFrame(chk)
VR_USGS = CHK[CHK.model == 'USGS'].sort_values('max_diff_pct_of_peak').iloc[0]['rupture_vel']
uR = cand[VR_USGS]
display(CHK.round(4).set_index(['model', 'rupture_vel']))
print(f'USGS rebuilt with {VR_USGS} km/s (the value that reproduces moment_rate.mr). '
      f'Subfaults: WISP {len(wR["mo"])} of {wR["dx"]:.2f} x {wR["dy"]:.2f} km, USGS {len(uR["mo"])} of {uR["dx"]:.2f} x {uR["dy"]:.2f} km')
assert CHK.groupby('model')['max_diff_pct_of_peak'].min().max() < 2.0, 'a rebuilt moment-rate function misses its published one'

S_W = along(*st.lonlat_to_km(WLO, WLA, EVLO, EVLA)); S_U = along(*st.lonlat_to_km(ULO, ULA, EVLO, EVLA))
SYM = dict(hypo=dict(marker='*', ms=12, mfc='yellow', mec='k', ls='none', label='Reviewed hypocentre = SubMIT E1'),
           wph=dict(marker='D', ms=7, mfc='cyan', mec='k', ls='none', label='W-phase centroid = WISP hypocentre'),
           usg=dict(marker='v', ms=8, mfc='white', mec='k', ls='none', label='USGS hypocentre'))
def nolab(k):
    return {k_: v for k_, v in SYM[k].items() if k_ != 'label'}
def ref_points(a, s_axis=True):
    a.plot(0, EVDP, **nolab('hypo'), zorder=6); a.plot(S_W, WDP, **nolab('wph'), zorder=6); a.plot(S_U, UDP, **nolab('usg'), zorder=6)
def outline(a, d):
    hz = d['dy'] / 2 * np.sin(np.radians(DIP))
    x0, x1 = d['s'].min() - d['dx'] / 2, d['s'].max() + d['dx'] / 2
    z0, z1 = d['dep'].min() - hz, d['dep'].max() + hz
    a.plot([x0, x1, x1, x0, x0], [z0, z0, z1, z1, z0], color='0.6', lw=0.6)
""")
md("""
### 11.1 Rupture in space and time

Each row shows where along strike (vertical axis) and when (horizontal axis) moment was released.
Colour is the moment rate per km along strike, on one scale for all rows. The right-hand panels give
the total moment per km along strike, i.e. where the moment ended up. SubMIT's subevents are drawn on
every row (circle = best model, horizontal bar = its duration, vertical bar = 95% range along strike)
so they can be read against the finite faults. Dashed lines mark constant speeds from the reviewed
hypocentre at the origin time.
""")
code(r"""
sbin = np.arange(-50, 111, 2.0); sc = 0.5 * (sbin[1:] + sbin[:-1]); ds = np.diff(sbin)[0]
def ffm_density(d):
    D = np.zeros((len(sc), len(tt)))
    for si, r in zip(d['s'], d['rates']):
        ov = np.clip(np.minimum(sbin[1:], si + d['dx'] / 2) - np.maximum(sbin[:-1], si - d['dx'] / 2), 0, None) / d['dx']
        D += ov[:, None] * r[None, :]
    return D / ds
def submit_density():
    D = np.zeros((len(sc), len(tt)))
    for i in range(nR):
        p = np.histogram([0.0] if (i == 0 and nR > 1) else s_sR[:, i], bins=sbin)[0].astype(float)
        D += (p / p.sum())[:, None] * ratesR[i][None, :]
    return D / ds
DS, DW, DU = submit_density(), ffm_density(wR), ffm_density(uR)
VMAX = max(DW.max(), DU.max())
loR, hiR = np.percentile(s_sR, [2.5, 97.5], axis=0)

fig = plt.figure(figsize=(9.0, 10.2))
gs = fig.add_gridspec(4, 2, height_ratios=[0.75, 1, 1, 1], width_ratios=[1, 0.2], hspace=0.22, wspace=0.05)
ax0 = fig.add_subplot(gs[0, 0])
ax0.fill_between(tt, uR['rates'].sum(0) / 1e19, color='0.75', lw=0, label='USGS finite fault')
ax0.plot(tt, wR['rates'].sum(0) / 1e19, color='#b2182b', lw=1.5, label='WISP finite fault (nb30)')
ax0.plot(tt, ratesR.sum(0) / 1e19, color='#08519c', lw=1.6, label=f'SubMIT, {LAB_R} run')
ax0.axvline(DT_WISP, color='0.4', lw=0.8, ls=':', label='W-phase centroid time')
ax0.set_ylabel('Moment rate\n($10^{19}$ N m/s)'); ax0.set_ylim(0, None)
ax0.legend(loc='upper left', fontsize=7.5)
ax0.set_title('(a) Moment-rate functions', loc='left', fontsize=10)
axes = [fig.add_subplot(gs[k, 0], sharex=ax0) for k in (1, 2, 3)]
prof = [fig.add_subplot(gs[k, 1], sharey=axes[k - 1]) for k in (1, 2, 3)]
titles = [f'(b) SubMIT, {LAB_R} run: each subevent spread over the positions of its ensemble',
          '(c) WISP finite fault (nb30), rebuilt from its subfaults', '(d) USGS finite fault, rebuilt from its subfaults']
YL = (-45, 95)
for k, (D, a, ttl) in enumerate(zip([DS, DW, DU], axes, titles)):
    im = a.pcolormesh(tt, sc, D / 1e17, cmap='hot_r', vmin=0, vmax=VMAX / 1e17, shading='auto', rasterized=True)
    a.set_title(ttl, loc='left', fontsize=10)
    a.set_ylabel('Along strike 226° (km)\nNE  ←    → SW')
    for v in (1, 2, 3):
        tv = np.array([0, 100]); a.plot(tv, v * tv, color='0.5', lw=0.7, ls=(0, (4, 3)), zorder=2)
        te = min(74, (YL[1] - 12) / v); a.text(te - 0.8, v * te, f'{v} km/s', fontsize=7, color='0.4', ha='right', va='bottom')
    for i in range(nR):
        a.errorbar(bR[i, 0], sR[i], xerr=bR[i, 3] / 2,
                   yerr=None if (i == 0 and nR > 1) else [[sR[i] - loR[i]], [hiR[i] - sR[i]]],
                   fmt='o', ms=4 + 5 * (st.mw_of(mR[i]) - 6.5), mfc='none' if k else '#6baed6', mec='#08519c',
                   ecolor='#08519c', lw=1.1, capsize=2, zorder=5)
        a.annotate(f'E{i+1}', (bR[i, 0], sR[i]), xytext=(-8, 6), textcoords='offset points', fontsize=8,
                   color='#08519c', fontweight='bold', ha='right')
    a.plot(0, 0, **nolab('hypo'), zorder=6); a.plot(DT_WISP, S_W, **nolab('wph'), zorder=6); a.plot(DT_USGS, S_U, **nolab('usg'), zorder=6)
    a.set_ylim(*YL)
    if k == 0:
        a.legend(handles=[plt.Line2D([], [], **v) for v in SYM.values()], loc='lower right', fontsize=7.5)
    plt.setp(a.get_xticklabels(), visible=(k == 2))
    p = prof[k]
    mom = np.trapezoid(D, tt, axis=1) / 1e18
    p.fill_betweenx(sc, mom, color=['#6baed6', '#b2182b', '0.55'][k], lw=0, alpha=0.9, step='mid')
    p.set_xlim(0, 6); plt.setp(p.get_yticklabels(), visible=False)
    if mom.max() > 6:
        j = int(np.argmax(mom)); p.annotate(f'E1: {mom[j]:.0f} (a fixed point)', (6, sc[j]), xytext=(-3, 8),
                                             textcoords='offset points', fontsize=6.5, ha='right', color='#08519c')
    plt.setp(p.get_xticklabels(), visible=(k == 2))
    if k == 0:
        p.set_title('Total moment', fontsize=9)
prof[-1].set_xlabel('Moment per km\n($10^{18}$ N m/km)')
plt.setp(ax0.get_xticklabels(), visible=False)
axes[-1].set_xlabel('Time after the origin, 12:34:28.83 UTC (s)')
ax0.set_xlim(-3, 75)
cax = fig.add_axes([0.14, 0.045, 0.5, 0.011])
cb = fig.colorbar(im, cax=cax, orientation='horizontal', extend='max')
cb.set_label('Moment rate per km along strike ($10^{17}$ N m/s/km); SubMIT exceeds the scale in E1 and E3')
fig.subplots_adjust(left=0.12, right=0.97, top=0.97, bottom=0.11)
fig.savefig(f'{FIG}/fig_submit_rupture_spacetime.png')
plt.show()
print('peak moment rate per km along strike: SubMIT %.2e, WISP %.2e, USGS %.2e N m/s/km' % (DS.max(), DW.max(), DU.max()))
""")
md("""
### 11.2 Snapshots on the fault plane

The same three models in 10-s windows, seen on the W-phase plane (along strike and depth). The
number in each panel is the share of that model's moment released in the window. The windows from
10 to 60 s hold at least 98% of the moment of every model.

- **SubMIT:** circle area is proportional to the moment the subevent releases in the window; the blue
  shading is its ensemble of positions.
- **Finite faults:** colour is the moment released in the window per km² of fault, on one scale for
  WISP and USGS. The grey rectangle is the extent of each model's fault.
- Dashed line: the top of SubMIT's depth grid (61 km).
""")
code(r"""
WIN = [(10, 20), (20, 30), (30, 40), (40, 50), (50, 60)]
def win_moment(rates, a_, b_):
    k = (tt >= a_) & (tt < b_)
    return np.trapezoid(rates[..., k], tt[k], axis=-1)
TOT = dict(S=mR.sum(), W=wR['mo'].sum(), U=uR['mo'].sum())
DMAX = max(max((win_moment(d['rates'], *ab) / (d['dx'] * d['dy'])).max() for ab in WIN) for d in (wR, uR))
zb = np.arange(55, 176, 3.0); sb2 = np.arange(-50, 111, 3.0)
fig, axs = plt.subplots(3, len(WIN), figsize=(10.2, 6.6), sharex=True, sharey=True)
shares = []
for j, (a_, b_) in enumerate(WIN):
    a = axs[0, j]
    ms_ = win_moment(ratesR, a_, b_)
    H = np.zeros((len(sb2) - 1, len(zb) - 1))
    for i in range(nR):
        if ms_[i] <= 0.002 * TOT['S']:
            continue
        h = np.histogram2d([0.0] if (i == 0 and nR > 1) else s_sR[:, i], [bR[0, 4]] if (i == 0 and nR > 1) else z_sR[:, i],
                           bins=[sb2, zb])[0]
        H += h / h.sum() * ms_[i]
    if H.max() > 0:
        a.pcolormesh(sb2, zb, np.ma.masked_less_equal(H.T, 0), cmap='Blues', vmin=0, vmax=H.max() * 1.1, shading='flat', rasterized=True)
    for i in range(nR):
        if ms_[i] > 0.002 * TOT['S']:
            r_ = 3 + 22 * np.sqrt(ms_[i] / TOT['S'])
            a.plot(sR[i], bR[i, 4], 'o', ms=r_, mfc='none', mec='#08519c', mew=1.3, zorder=7)
            if ms_[i] > 0.03 * TOT['S']:
                right = (i > 0) and sR[i] < 60
                a.annotate(f'E{i+1}', (sR[i], bR[i, 4]), xytext=(r_ / 2 + 3, -r_ / 2 - 4) if right else (-r_ / 2 - 3, -r_ / 2 - 4),
                           textcoords='offset points', ha='left' if right else 'right', va='top', fontsize=7.5,
                           color='#08519c', fontweight='bold', zorder=8)
    a.text(0.97, 0.04, f'{ms_.sum() / TOT["S"]:.0%}', transform=a.transAxes, ha='right', fontsize=8)
    a.set_title(f'{a_}–{b_} s', fontsize=9)
    row_sh = {'window (s)': f'{a_}-{b_}', f'SubMIT {LAB_R}': ms_.sum() / TOT['S']}
    for row, d, key, name in [(1, wR, 'W', 'WISP'), (2, uR, 'U', 'USGS')]:
        a = axs[row, j]
        hz = d['dy'] / 2 * np.sin(np.radians(DIP))
        mw_ = win_moment(d['rates'], a_, b_)
        pc = PatchCollection([Rectangle((si - d['dx'] / 2, zi - hz), d['dx'], 2 * hz) for si, zi in zip(d['s'], d['dep'])],
                             cmap='hot_r', edgecolor='none')
        pc.set_array(mw_ / (d['dx'] * d['dy']) / 1e16); pc.set_clim(0, DMAX / 1e16); a.add_collection(pc)
        outline(a, d)
        a.text(0.97, 0.04, f'{mw_.sum() / TOT[key]:.0%}', transform=a.transAxes, ha='right', fontsize=8,
               bbox=dict(fc='white', ec='none', pad=1.5), zorder=9)
        row_sh[name] = mw_.sum() / TOT[key]
    shares.append(row_sh)
    for row in range(3):
        ref_points(axs[row, j]); axs[row, j].axhline(61, color='#3182bd', ls='--', lw=0.6)
axs[0, 0].set_xlim(-45, 95); axs[0, 0].set_ylim(172, 55)
for row, name in enumerate([f'SubMIT\n({LAB_R} run)', 'WISP\n(nb30)', 'USGS']):
    axs[row, 0].set_ylabel(f'{name}\nDepth (km)')
for j in range(len(WIN)):
    axs[-1, j].set_xlabel('Along strike (km)\nNE ←  → SW', fontsize=8)
cax = fig.add_axes([0.25, 0.075, 0.5, 0.012])
cb = fig.colorbar(pc, cax=cax, orientation='horizontal')
cb.set_label('Finite faults: moment released in the window per subfault area ($10^{16}$ N m/km²)')
fig.subplots_adjust(left=0.09, right=0.99, top=0.95, bottom=0.2, wspace=0.06, hspace=0.08)
fig.savefig(f'{FIG}/fig_submit_rupture_snapshots.png')
plt.show()
SH = pd.DataFrame(shares).set_index('window (s)')
SH.loc['10-60 total'] = SH.sum()
display((SH * 100).round(1).astype(str) + '%')
""")
md("""
### 11.3 Animation

The same comparison second by second (frames every 1 s, 0–70 s). Top: the three moment-rate
functions and the current time. Below, on the fault plane:
- **SubMIT:** filled circle area is proportional to the current moment rate; the dashed circle grows
  with the moment released so far;
- **finite faults:** colour is the current moment rate per km²; grey marks subfaults that have finished
  slipping, darker for more moment.

![Rupture animation](../reports/colombia_2026/submit/colombia_submit_rupture.gif)
""")
code(r"""
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import Normalize
FR = np.arange(0, 71, 1.0)
idx = [int(np.argmin(np.abs(tt - f))) for f in FR]
RMAX = max((d['rates'] / (d['dx'] * d['dy'])).max() for d in (wR, uR))
norm = Normalize(0, RMAX / 1e16); cm_ = plt.get_cmap('hot_r')
cum = {id(d): np.cumsum(d['rates'], axis=1) * dt_ for d in (wR, uR)}
was_on = plt.isinteractive(); plt.ioff()
fig = plt.figure(figsize=(10.0, 5.4))
gsa = fig.add_gridspec(2, 3, height_ratios=[0.55, 1], hspace=0.38, wspace=0.08)
axm = fig.add_subplot(gsa[0, :])
axm.fill_between(tt, uR['rates'].sum(0) / 1e19, color='0.75', lw=0, label='USGS')
axm.plot(tt, wR['rates'].sum(0) / 1e19, color='#b2182b', lw=1.4, label='WISP (nb30)')
axm.plot(tt, ratesR.sum(0) / 1e19, color='#08519c', lw=1.4, label=f'SubMIT ({LAB_R} run)')
tl = axm.axvline(0, color='k', lw=1.2)
axm.set_xlim(-2, 72); axm.set_ylim(0, None); axm.set_ylabel('Moment rate\n($10^{19}$ N m/s)', fontsize=8)
axm.set_xlabel('Time after the origin, 12:34:28.83 UTC (s)', fontsize=8)
axm.legend(loc='upper left', fontsize=7.5)
pan = [fig.add_subplot(gsa[1, k]) for k in range(3)]
colls = []
for k, (a, name) in enumerate(zip(pan, [f'SubMIT ({LAB_R} run)', 'WISP (nb30)', 'USGS'])):
    a.set_title(name, fontsize=9); a.set_xlim(-45, 95); a.set_ylim(172, 55)
    a.set_xlabel('Along strike (km), NE ← → SW', fontsize=8)
    ref_points(a)
    if k:
        a.set_yticklabels([])
pan[0].set_ylabel('Depth (km)')
for a, d in [(pan[1], wR), (pan[2], uR)]:
    hz = d['dy'] / 2 * np.sin(np.radians(DIP))
    pc = PatchCollection([Rectangle((si - d['dx'] / 2, zi - hz), d['dx'], 2 * hz) for si, zi in zip(d['s'], d['dep'])], edgecolor='none')
    a.add_collection(pc); colls.append((pc, d)); outline(a, d)
circ_now = pan[0].scatter(sR, bR[:, 4], s=np.zeros(nR), c='#3182bd', alpha=0.75, edgecolors='#08519c', zorder=7)
circ_done = pan[0].scatter(sR, bR[:, 4], s=np.zeros(nR), facecolors='none', edgecolors='0.45', linestyles='--', zorder=5)
labs = [pan[0].text(sR[i] - 6, bR[i, 4] - 8 if bR[i, 4] > 75 else bR[i, 4] + 14, f'E{i+1}', fontsize=8, color='#08519c',
                    fontweight='bold', ha='right', visible=False) for i in range(nR)]
ttl = fig.suptitle('', fontsize=11, y=0.995)
cbx = fig.add_axes([0.92, 0.1, 0.012, 0.42])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cm_), cax=cbx)
cb.set_label('Moment rate per area\n($10^{16}$ N m/s/km²)', fontsize=7.5); cb.ax.tick_params(labelsize=7)
fig.text(0.08, 0.005, 'SubMIT: filled circle area ∝ current moment rate; dashed circle = moment released so far.   '
         'Finite faults: colour = current moment rate; grey = slip finished (darker = more moment).', fontsize=7, color='0.3')
fig.subplots_adjust(left=0.08, right=0.9, top=0.9, bottom=0.1)
SMAX = ratesR.max()
def frame(n):
    i = idx[n]
    tl.set_xdata([tt[i], tt[i]])
    for pc, d in colls:
        dens = d['rates'][:, i] / (d['dx'] * d['dy'])
        rgba = cm_(norm(dens / 1e16))
        live = dens > 0.02 * RMAX
        done = (cum[id(d)][:, i] / d['mo'] > 0.5) * np.sqrt(d['mo'] / d['mo'].max()) * 0.55
        bg = np.column_stack([np.full((len(done), 3), 0.45), done])
        pc.set_facecolor(np.where(live[:, None], rgba, bg))
    circ_now.set_sizes(900 * ratesR[:, i] / SMAX)
    cum_s = np.array([np.trapezoid(r[:i + 1], tt[:i + 1]) for r in ratesR]) / mR
    circ_done.set_sizes(np.where(cum_s > 0.05, 300 * cum_s * mR / mR.max(), 0))
    for k in range(nR):
        labs[k].set_visible(cum_s[k] > 0.02)
    ttl.set_text(f'Colombia Mw 7.4 rupture, t = {FR[n]:.0f} s after the origin')
    return []
ani = FuncAnimation(fig, frame, frames=len(FR), blit=False)
ani.save(f'{FIG}/colombia_submit_rupture.gif', writer=PillowWriter(fps=6), dpi=90)
plt.close(fig)
if was_on:
    plt.ion()
print('wrote', f'{FIG}/colombia_submit_rupture.gif', f'({os.path.getsize(f"{FIG}/colombia_submit_rupture.gif") / 1e6:.1f} MB, {len(FR)} frames)')
""")
md("""
### 11.4 Where the SubMIT subevents sit relative to the two fault planes

SubMIT has no fault plane. The table gives each subevent's position in the fault coordinates above
and its distance off each finite-fault plane, with 95% ranges from the ensemble. Positive is north-west
of the plane, the side it dips towards (the hanging wall). Both planes have strike 226° and dip 72°, so
they are parallel; WISP's passes through the W-phase centroid, where nb30 anchored it, and the USGS one
through the USGS hypocentre. The snapshots of 11.2 cannot show this offset, since they project
everything onto the plane.

SubMIT measures every position from E1, which it fixes at the reviewed hypocentre, so these distances
hold only if the rupture began there. The second table repeats the test for the largest later subevent
of every run (the default run's is held on the edge of its box, so its numbers are not free).
""")
code(r"""
def plane_offset(x, y, depth, lo0, la0, z0):
    # signed distance (km) from the plane of strike STRIKE and dip DIP through (lo0, la0, z0); positive on the
    # hanging-wall side, i.e. north-west of the plane (it dips to the north-west); x, y, depth may be arrays
    x0, y0 = st.lonlat_to_km(lo0, la0, EVLO, EVLA)
    sv = np.array([np.sin(np.radians(STRIKE)), np.cos(np.radians(STRIKE)), 0.0])
    dh = np.array([np.sin(np.radians(STRIKE + 90)), np.cos(np.radians(STRIKE + 90)), 0.0])   # dip direction (NW)
    dd = np.cos(np.radians(DIP)) * dh + np.sin(np.radians(DIP)) * np.array([0, 0, -1.0])     # down-dip, z up
    n = np.cross(sv, dd)
    if n @ dh < 0:
        n = -n
    return (np.asarray(x) - x0) * n[0] + (np.asarray(y) - y0) * n[1] - (np.asarray(depth) - z0) * n[2]
rowsP = []
for i in range(nR):
    t, x, y, T, z = bR[i]
    fixed = (i == 0 and nR > 1)
    r_ = {'subevent': f'E{i+1}', 'time (s)': round(t, 1), 'along strike (km)': round(float(sR[i]), 1),
          '95% along strike (km)': '-' if fixed else f'{loR[i]:.0f} to {hiR[i]:.0f}', 'depth (km)': round(z, 1)}
    for name, ref in [('WISP', (WLO, WLA, WDP)), ('USGS', (ULO, ULA, UDP))]:
        r_[f'off the {name} plane (km)'] = round(float(plane_offset(x, y, z, *ref)), 1)
        if not fixed:
            off = plane_offset(sampR[:, i, 1], sampR[:, i, 2], sampR[:, i, 4], *ref)
            r_[f'95% off the {name} plane (km)'] = f'{np.percentile(off, 2.5):.0f} to {np.percentile(off, 97.5):.0f}'
        else:
            r_[f'95% off the {name} plane (km)'] = '- (fixed)'
    rowsP.append(r_)
PLANE = pd.DataFrame(rowsP).set_index('subevent')
display(PLANE)
ux_, uy_ = st.lonlat_to_km(ULO, ULA, EVLO, EVLA)
print(f'the two planes are parallel; the USGS hypocentre lies {float(plane_offset(ux_, uy_, UDP, WLO, WLA, WDP)):.1f} km off the WISP plane '
      f'(positive = north-west, the hanging-wall side)')

# the same test for the largest later subevent of every SubMIT run: does the answer depend on the run?
rowsQ = []
for lab_, R_ in (RUNS.items() if 'RUNS' in globals() else [('default', RR)]):
    if R_['samp'] is None:
        continue
    b_, s_ = R_['best'], R_['samp'][1]
    k_ = 1 + int(np.argmax(R_['m0'][1:])) if R_['nsel'] > 1 else 0
    q_ = {'run': lab_, 'subevent': f'E{k_+1}', 'time (s)': round(b_[k_, 0], 1),
          'along strike (km)': round(float(along(b_[k_, 1], b_[k_, 2])), 1), 'depth (km)': round(b_[k_, 4], 1)}
    for name, ref in [('WISP', (WLO, WLA, WDP)), ('USGS', (ULO, ULA, UDP))]:
        off = plane_offset(s_[:, k_, 1], s_[:, k_, 2], s_[:, k_, 4], *ref)
        q_[f'off the {name} plane (km)'] = (f'{float(plane_offset(b_[k_, 1], b_[k_, 2], b_[k_, 4], *ref)):+.1f} '
                                            f'[{np.percentile(off, 2.5):.0f}, {np.percentile(off, 97.5):.0f}]')
    rowsQ.append(q_)
PLANE_RUNS = pd.DataFrame(rowsQ).set_index('run')
print('largest later subevent of every SubMIT run (brackets: 95% of the ensemble):')
display(PLANE_RUNS)
""")
md("""
**Cross-section across strike.** Looking along strike towards the south-west: horizontal axis =
distance perpendicular to strike from the reviewed epicentre (positive to the north-west), vertical
axis = depth. Each finite fault is a line: one dot per row of subfaults (one depth), its area
proportional to the moment of that row. SubMIT's subevents are drawn with their ensembles (95% of the
samples inside the contour).
""")
code(r"""
dh_ = np.array([np.sin(np.radians(STRIKE + 90)), np.cos(np.radians(STRIKE + 90))])
def perp(x, y):
    return np.asarray(x) * dh_[0] + np.asarray(y) * dh_[1]
fig, ax = plt.subplots(figsize=(6.4, 5.6))
# every row of subfaults (one depth) projects to one point across strike: dot area = moment of the row
rows_ = {}
for key, d in (('W', wR), ('U', uR)):
    cx, cy = st.lonlat_to_km(d['lon'], d['lat'], EVLO, EVLA)
    dep_r = np.round(d['dep'], 1)
    rows_[key] = [(perp(cx, cy)[dep_r == z].mean(), z, d['mo'][dep_r == z].sum()) for z in np.unique(dep_r)]
mmax = max(r[2] for v in rows_.values() for r in v)
for key, c, name in [('W', '#b2182b', 'WISP fault (nb30), one dot per row of subfaults'), ('U', '0.35', 'USGS fault, one dot per row')]:
    R_ = np.array(rows_[key])
    ax.plot(R_[:, 0], R_[:, 1], '-', color=c, lw=0.8, alpha=0.6)
    ax.scatter(R_[:, 0], R_[:, 1], s=6 + 260 * R_[:, 2] / mmax, c=c, alpha=0.7, edgecolors='none', label=name)
from scipy.stats import gaussian_kde
for i in range(nR):
    if i == 0 and nR > 1:
        continue
    XZ_ = np.vstack([perp(sampR[:, i, 1], sampR[:, i, 2]), sampR[:, i, 4]])
    sub = XZ_[:, ::max(1, XZ_.shape[1] // 4000)]
    kde = gaussian_kde(sub)
    gx, gz = np.meshgrid(np.linspace(-60, 40, 201), np.linspace(50, 180, 261))
    dens = kde(np.vstack([gx.ravel(), gz.ravel()])).reshape(gx.shape)
    lev = np.sort(kde(sub))[int(0.05 * sub.shape[1])]          # density level that holds 95% of the samples
    ax.contour(gx, gz, dens, levels=[lev], colors='#08519c', linewidths=1.0)
for i in range(nR):
    ax.plot(perp(bR[i, 1], bR[i, 2]), bR[i, 4], 'o', ms=4 + 5 * (st.mw_of(mR[i]) - 6.5), mfc='#6baed6', mec='#08519c',
            zorder=6, label='SubMIT subevents (95% contours)' if i == 0 else None)
    ax.annotate(f'E{i+1}', (perp(bR[i, 1], bR[i, 2]), bR[i, 4]), xytext=(10, -4) if i == 0 else (-10, 8),
                textcoords='offset points', fontsize=9, color='#08519c', fontweight='bold', ha='left' if i == 0 else 'right')
ax.plot(0, EVDP, **SYM['hypo'], zorder=7)
ax.plot(perp(*st.lonlat_to_km(WLO, WLA, EVLO, EVLA)), WDP, **SYM['wph'], zorder=7)
ax.plot(perp(*st.lonlat_to_km(ULO, ULA, EVLO, EVLA)), UDP, **SYM['usg'], zorder=7)
ax.axhline(61, color='#3182bd', ls='--', lw=0.6)
ax.text(38, 60, 'top of the SubMIT depth grid', fontsize=7, color='#3182bd', ha='right', va='bottom')
ax.set_xlim(-60, 40); ax.set_ylim(180, 50)
ax.set_xlabel('Distance across strike from the epicentre (km)\nSE  ←    → NW (the planes dip this way)')
ax.set_ylabel('Depth (km)')
ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=7.5)
fig.tight_layout(); fig.savefig(f'{FIG}/fig_submit_rupture_across_strike.png', bbox_inches='tight')
plt.show()
""")

# ------------------------------------------------------------------------------------------ summary
md("""
## Comprehensive summary (computed)

Every value below is computed in this notebook from the files of the run and of the two finite
faults.
""")
code(r"""
summ = [
    ('SubMIT commit / setup', commit.split()[0] + ' (unedited); 16 chains; defaults of ./submit run'),
    ('data in the selected inversion', f'{len(P_)} P stations (gap {az_gap(P_.az):.0f}°), {len(SH_)} SH (gap {az_gap(SH_.az):.0f}°), {len(loc)} regional'),
    ('stations removed by the SNR rule although P passed', f'{len(sh_only)}: ' + ', '.join(sh_only.index)),
    ('ROADMAP S3 verdict', 'PASS' if S3['pass'].all() else 'FAIL: ' + ', '.join(S3.loc[~S3['pass'], 'criterion'])),
    ('selected number of subevents', f'{N_SEL} (lowest AIC N = {N_LOW}); L-curve ' + ', '.join(f"{r['misfit']:.3f}" for r in rows)),
    ('chains within 2% of the best', f'{n_2pct} of {n_chain}'),
]
for i in range(N_SEL):
    t, x, y, T, z = best[i]
    a_, d_ = az_dist(x, y)
    where = 'at the hypocentre' if (i == 0 and N_SEL > 1) else f'{d_:.0f} km at az {a_:.0f} from E1'
    summ.append((f'E{i+1}', f't {t:.1f} s, {where}, depth {z:.0f} km, duration {T:.1f} s, '
                            f'Mw {st.mw_of(m0s[i]):.2f}, {m0s[i]/m0s.sum():.0%} of M0, Kagan {st.kagan(fm[i], wpha):.0f}° to W-phase'))
summ += [
    ('total moment', f'{M0_TOT:.3e} N m = Mw {st.mw_of(M0_TOT):.2f} IASPEI ({st.mw_submit(M0_TOT):.2f} SubMIT formula); W-phase {st.m0_of(wpha):.3e}'),
    ('share of the total tensor (projection) E1, E2, ...', ', '.join(f'{v:.0%}' for v in PROJ) +
     f'; scalar moments sum to {m0s.sum() / M0_TOT:.2f} x the total (the mechanisms differ)'),
    ('SubMIT moment centroid time (projection-weighted)', f'{np.sum(PROJ * best[:, 0]):.1f} s; W-phase centroid time {DT_WISP:.1f} s'),
    ('moment-rate centroid time: SubMIT (scalar) / WISP / USGS / W-phase',
     ' / '.join(f'{v:.1f}' for v in MR['tc']) + f' / {DT_WISP:.1f} s after the origin'),
    ('T5-95: SubMIT / WISP / USGS', ' / '.join(f'{a:.1f}-{b:.1f}' for a, b in zip(MR['t05'], MR['t95'])) + ' s'),
    ('moment centroid: SubMIT / WISP / USGS / W-phase (km from epicentre, azimuth)',
     ' / '.join(f"{C.loc[k, 'distance (km)']:.0f} km az {C.loc[k, 'azimuth (deg)']:.0f}" for k in
                ['SubMIT: moment-weighted centroid of the subevents', 'WISP: moment-weighted centroid',
                 'USGS: moment-weighted centroid', 'W-phase centroid'])),
    ('high-slip patches (>= 50% of peak): WISP / USGS',
     ' / '.join(f"{C.loc[k, 'distance (km)']:.0f} km az {C.loc[k, 'azimuth (deg)']:.0f}, {C.loc[k, 'depth (km)']:.0f} km deep" for k in
                ['WISP: patches with slip >= 50% of peak', 'USGS: patches with slip >= 50% of peak'])),
    ('Zhe Jia (README v3)', 'N = 2 tied with 3; E1 at the hypocentre at 25.7 s; E2 34 km SSW at 49.9 s'),
]
for lab, R_ in (RUNS.items() if 'RUNS' in globals() else []):
    if lab == 'default':
        continue
    late_ = int(np.argmax(R_['m0'][1:])) + 1 if R_['nsel'] > 1 else 0
    t, x, y, T, z = R_['best'][late_]; a_, d_ = az_dist(x, y)
    summ.append((f'deviation run: {lab}',
                 f"{len(R_['P'])} P, {len(R_['SH'])} SH; N = {R_['nsel']}; L-curve " + ', '.join(f"{r['misfit']:.3f}" for r in R_['rows']) +
                 f"; on a bound: {'; '.join(bound_hits(R_['best'], R_['sp'], R_['nsel'])) or 'none'}; largest later subevent E{late_+1} "
                 f"{t:.1f} s, {d_:.0f} km az {a_:.0f}, {along(x, y):.0f} km along strike, {z:.0f} km deep, Mw {st.mw_of(R_['m0'][late_]):.2f}; "
                 f"{R_['by35']:.0%} of the moment by 35 s; centroid time {R_['tc']:.1f} s"))
with pd.option_context('display.max_colwidth', 200):
    display(pd.DataFrame(summ, columns=['item', 'value']).set_index('item'))
""")
md(CLOSING)

json.dump(nb, open(OUT, "w"), indent=1)
print("wrote", OUT, len(nb["cells"]), "cells")
