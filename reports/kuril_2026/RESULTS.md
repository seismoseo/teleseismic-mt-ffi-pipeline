# 2026-12-18 Mw 7.1 Kuril intraslab (us7000u727) — our results

## Blind-test status (read first)

| | time (UTC) |
|---|---|
| Our freeze of the pre-FFM USGS state | **2026-12-18 17:38:22Z** |
| Our MTUQ point-source solution written | **2026-12-18 17:52:50Z** |
| USGS finite fault posted (model1 / model0) | 2026-12-18 18:52:59Z / 18:56:06Z |

**Blind:** the MTUQ point-source mechanism only (written 1 h before the USGS FFM appeared).
**Retrospective:** everything finite-fault (WISP, SubMIT). USGS beat us to the FFM by ~75 min
while the syngine/MPI/PATH toolchain was being repaired. Labelled as such everywhere.

Evidence kept here: `FREEZE_TIMESTAMP.txt`, `usgs_us7000u727.geojson` (frozen, contains NO
finite-fault product), `usgs_us7000u727_withFFM_20261219.geojson` (today's feed, for comparison).

## Event

2026-12-18 12:54:45.853 UTC, 44.0264 N 147.6085 E, 79.744 km, Mww 7.1.
Intraslab, down-dip compression in the upper plane of the double seismic zone; the P axis
(az 126, plunge 39) is sub-parallel to the slab up-dip direction. Neither nodal plane parallels
the slab interface (~045 strike), so slab geometry cannot discriminate the planes.

## MTUQ point source — BLIND

| | MTUQ | USGS W-phase / FFM plane |
|---|---|---|
| strike/dip/rake | 148.5 / 42.5 / 6.8 | 152.05 / 35.87 / −7.78 |
| Mw | 6.95 | 7.10 |
| M0 (dyne-cm) | 3.350e26 | 5.665e26 |

**Kagan angle 18.6°.** M0 ratio USGS/MTUQ = 1.70 — the expected point-source shortfall for a
~12 s rupture. 60 stations, azimuth-balanced (gap 77° → 64°; see `wisp_data_to_mtuq_balanced.py`).

## WISP finite fault — retrospective

44 stations with body + surface waves, both nodal planes, `ffm model run auto_model`,
then `shift_match` (standing rule 1).

| plane | misfit | Mw | M0 (dyne-cm) | mean rake | max slip |
|---|---|---|---|---|---|
| NP1 (152.05/35.87) | 0.2147 | 7.10 | 5.598e26 | −1.4 | 2.89 m |
| **NP1_shift** | **0.1920** | 7.10 | 5.615e26 | −2.5 | 3.00 m |
| NP2 (248.37/85.45) | 0.2199 | 7.10 | 5.576e26 | −124.0 | 3.02 m |
| **NP2_shift** | **0.1899** | 7.10 | 5.597e26 | −124.3 | 3.63 m |

USGS for comparison: model1 Mw 7.102, M0 5.665e26, rake −7.78, max slip 1.65 m, Vr 2.01 km/s;
model0 Mw 7.104, M0 5.695e26, rake −125.62, max slip 1.63 m, Vr 2.13 km/s.

### What agrees
- **Mw 7.10 on both planes, matching USGS to two decimals.** M0 within 1–2%.
- Slip-weighted mean rake within 1.3–6.4° of the USGS rake on the matching plane.
- shift_match improved both planes (−10.6% NP1, −13.7% NP2), consistent with the ~12% seen on
  Al Haouz; Mw unchanged, as expected.

### What differs — and why (reconciled)
- **Max slip ~1.8–2.2× USGS** (3.0–3.6 m vs 1.63–1.65 m) at the same total moment.
  **Cause: fault-plane area, not a disagreement about the rupture.** WISP auto_model chose a
  15 × 15 grid of 2.75 × 2.27 km cells = **41.2 × 34.0 km**; USGS used **94.9 × 78.3 km**, an area
  **5.3× larger**. The same M0 spread over 1/5 of the area must give a higher peak slip.
  Consistency checks:
  - M0 recomputed from the slip field (mu = 6.5e10 Pa at 80 km): 5.41e26 dyne-cm vs 5.615e26
    reported — agrees to ~4%, so the slip field and the reported moment are self-consistent.
  - The rupture is **not** clipped by the smaller box: peak slip sits well inside it, and the
    boundary ring carries only **6.7% (NP1_shift) / 4.3% (NP2_shift)** of the total slip, with
    edge slip 10–15% of peak. A fault truncating the rupture would show high slip at the edge.

  So both models place the same moment in a compact asperity; USGS simply solved on a larger
  canvas with most of it near zero. Comparing peak slip between them is not meaningful without
  equalising the fault area or comparing slip integrated over a common patch.

### Kinematics (computed from our Solution.txt, not taken from USGS)

| | NP1_shift | NP2_shift | USGS |
|---|---|---|---|
| peak slip | 3.00 m @ 79.7 km | 3.63 m @ 77.4 km | 1.63–1.65 m |
| implied Vr (slip > 20% peak) | **2.10 km/s** | **1.83 km/s** | 2.01–2.13 km/s |
| rupture duration (max t_rup) | 12.0 s | 12.0 s | — |
| mean rise (t_ris + t_fal) | 3.64 s | 3.52 s | 7.45–7.63 s |
| depth range of slip > 20% | 74.4–87.7 km | 70.7–88.7 km | — |

Vr is **not** a fitted output here: it is regressed from t_rup against distance from the
hypocentral cell over the cells carrying > 20% of peak slip. **NP1_shift's 2.10 km/s falls inside
the USGS range (2.01–2.13) without having been told it**, which is an independent confirmation of
the slow intraslab rupture. NP2_shift is slower (1.83).

Peak slip sits essentially AT the hypocentral depth (79.7 km vs the USGS 79.744 km hypocentre) on
NP1_shift — the rupture does not migrate far in depth, consistent with a compact asperity.

**Rise time disagrees**: ours is ~3.5–3.6 s against the USGS 7.45–7.63 s, a factor ~2. This is the
same trade-off family as the peak-slip difference: a smaller fault with shorter rise times and
higher peak slip can carry the same moment and fit band-limited teleseismic data about as well.
Not reconciled; it would need the two models compared at a common parameterisation.

### Plane discrimination — a pre-registered check
Before running we recorded: USGS ran both planes and could not discriminate (M0 differs 0.5%), so
a **large** preference from us would indicate over-confident errors rather than a better result.
Outcome: NP1 better by **2.4%** unshifted; after shift_match the order **reverses** (NP2_shift
0.1899 < NP1_shift 0.1920, 1.1%). Both differences are well inside what a teleseismic data set
can resolve. **Our pipeline reproduces the USGS ambiguity — it does not spuriously break it.**
No plane is claimed.

## Toolchain faults found and fixed (2026-12-19)

1. **syngine 301.** IRIS now redirects `service.iris.edu/irisws/syngine/1` to
   `service.earthscope.org`; MTUQ's vendored client does not follow redirects, and under MPI the
   HTTPError surfaced as a silent hang. Fixed by passing the EarthScope URL to
   `Client(path_or_url=...)` in `15_run_mtuq_dc.py`. MTUQ itself is NOT edited.
2. **Path length (standing rule 5 has a hole).** `wisp_shift_match.py` calls `pathlib.resolve()`,
   which expands symlinks — so a short symlink does NOT satisfy the ~100-char Fortran limit; the
   real path must be short. auto_model's own run path was 108 chars. Fixed by copying the run to
   `/tmp/kuril_ffm` (40 chars) before shifting.
3. **Plot failures masquerading as run failures.** `WISP_EXIT=1` and a bogus
   `ModuleNotFoundError: cartopy` were both cosmetic/environmental, not inversion failures. But a
   pygmt `load_earth_relief` exception DID abort shift_match before any shift was applied, leaving
   an `NP1_shift` whose misfit equalled unshifted NP1 — a result that looked finished but was not.
   Fixed with `wisp_shift_match_noplot.py` (`plot_sol=False`); the original is untouched.
   **Lesson: a cosmetic traceback can still abort real work — verify the numbers changed.**
4. **Stale venv shadowing conda (4× today).** `conda activate` is overridden by
   `korea_mtuq/.conda-pyfk` earlier in PATH. Symptoms were misleading each time (missing mtuq,
   missing mpiexec.hydra, unknown FDSN shortcut `EARTHSCOPE`, missing cartopy). Fixed by pinning
   absolute interpreter paths.

## SubMIT multiple-subevent inversion (retrospective)

Selected **N = 1**, which is the physically correct answer: the finite faults give one compact
asperity and one dominant moment-rate pulse at ~5.4 s, so a single point source is the right
description of this rupture.

| N | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| best misfit | **2.2265** | 2.4763 | 2.4894 | 2.5155 | 2.5615 |

The misfit rises monotonically over the whole grid. With a nested model and a converged sampler
that is impossible (N = 2 contains N = 1 as a special case), so the N >= 2 chains did not
converge.

**Cause.** The event has exactly one aftershock in the global catalogue (checked directly: 30
days, 42-46 N / 145-150.5 E, any depth, any magnitude). `caldens.py` needs >= 10 for a density
prior, so the spatial prior falls back to uniform +/-100 km. N = 1 then collapses onto `cen_min`
(1.58 s vs 1.5) and `dura_min` (3.10 s vs 3), which leaves 0.08 s of room against the 42.75 s
`t_gap` the warm start requires -- so `0 of 16 chains started from the best model with one
subevent fewer`, and every N >= 2 chain starts cold inside the +/-101 km box.

**Selected model (step 4).** Mw 7.14 (catalogue 7.1), centroid 1.58 s, duration 3.16 s, depth
73.6 km; nodal planes 248/86/-125 and 152/36/-8, **1 deg from the catalogue mechanism**.
13/16 chains within 1% of the global best, 16/16 within 2%; split R-hat up to 1.38 -- the chains
broadly agree but the posterior is not crisply converged, consistent with a source pressed
against its lower bounds.

**Two gaps in SubMIT's own checks**, worth reporting upstream:
1. `widen_centroid_range_while_on_bound()` tests and widens only `cen_max`; there is no
   lower-bound test, and `plot_lcurve.py` tests only the time bound. A model resting on
   `cen_min`, `dura_min` or any spatial bound is invisible to SubMIT.
2. A failed warm start is printed as information, but it is a sufficient condition for the
   N >= 2 result to be meaningless and could be a hard error.

For simple ruptures: if the N = 1 solution lands on `cen_min`/`dura_min`, report N = 1 directly
rather than scanning upward.

## Tectonic setting

Intraslab, not interface. The regional catalogue (7832 events, M >= 4.5, 1976-2026,
40.5-48.5 N / 143-155 E) shows a Wadati-Benioff zone to 511 km; the event sits at 80 km
inside the dipping Pacific slab, below a megathrust that bottoms out near 50-60 km.
Confirmed independently by the mechanism (down-dip extension, rake ~ -8 deg on a
shallow-dipping plane, not interface thrusting) and by the slow rupture velocity
(2.10 km/s, ~0.45 Vs). Low intraslab aftershock productivity at this depth is the root
cause of the SubMIT warm-start failure above.

## Why the WISP and SubMIT durations differ (~10 s vs ~4 s)

Mostly a definition mismatch, not a disagreement.

SubMIT's duration parameter is the **full width at 10% of the peak** of a Gaussian
moment-rate pulse (`forward_model.c`: sigma = duration / (2*sqrt(2*ln10))), truncated at
+/- duration/1.5. It is not the time the fault was slipping.

Measured the same way on both (WISP MRF rebuilt from Solution.txt, validated to 0.3% on M0):

| measure | WISP | SubMIT | ratio |
|---|---|---|---|
| full support (>1% of peak) | 15.90 s | 4.21 s | 3.78 |
| full width at 10% of peak | 11.01 s | 3.16 s | 3.49 |
| FWHM | 2.87 s | 1.73 s | 1.66 |

The residual 1.7x is the truncation: 41.1% of WISP's moment lies in the ramp-up and coda
outside SubMIT's 3.33-7.55 s window, so SubMIT compensates with a pulse 2.6x taller.
Total moment is conserved -- both give Mw 7.10. Bandwidth differs too (SubMIT 0.005-0.2 Hz;
WISP body waves to 0.125 Hz with four 2 s time windows that can build a tail).

Honest statement: **centroid duration ~3 s within a total source process of ~16 s**,
dominated by one pulse peaking at 5.4 s. This does NOT explain the open rise-time gap
(ours ~3.5 s vs USGS 7.45-7.63 s), which remains a real parameterisation difference.

## Is SubMIT's moment tensor independent? No.

`CMTscaling= 3` with `TotalMomentTensor= totalmt.dat` anchors the summed subevent tensors to
the W-phase solution we supplied (values above ~1e-5 begin to constrain); `MechanismSigma= 10`
holds each subevent within ~10 deg of that reference DC. The mechanism is prior-dominated by
construction.

| solution | Kagan vs Mww | independent? |
|---|---|---|
| **MTUQ DC grid search** | **18.6 deg** | **yes -- blind, nothing from USGS entered it** |
| WISP NP1_shift | 0.0 deg | no: plane fixed to the Mww nodal plane |
| SubMIT N=1 | 0.2 deg | no: CMTscaling = 3 anchor |
| USGS Mwc / Mwb | 5.2 / 1.1 deg | USGS internal spread, for scale |

Only MTUQ's 18.6 deg answers "did we independently recover the mechanism?". USGS's own
methods differ by 1-8 deg among themselves. SubMIT's 0.2 deg must never be quoted as
validation -- it checks our plumbing (we hand-built totalmt.dat after the toolchain kept a
wrong-event template), not the Earth. What SubMIT *does* constrain independently: the number
of subevents and each subevent's centroid time, location, depth and duration.
