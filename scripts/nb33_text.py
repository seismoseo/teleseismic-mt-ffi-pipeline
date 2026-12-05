"""Markdown text of notebook 33 (imported by build_nb33_colombia_submit.py). The numbers quoted here are
the ones the notebook computes; the builder is re-run whenever they change."""

TITLE = """
# SubMIT v3 on the 2026 Mw 7.4 Colombia intermediate-depth earthquake

**Event:** us6000tjl2, 2026-08-10 12:34:28.83 UTC, 4.860°N 76.256°W, 116 km deep, Mww 7.4. It lies
in the Cauca intermediate-depth cluster of the subducting Nazca slab.

**Companions:**
- nb30: blind test with WISP, frozen before the USGS finite fault.
- nb31: the 35-s weak beginning of this earthquake.

**What this notebook does:** it applies Zhe Jia's SubMIT v3 (Bayesian multiple-subevent inversion,
[github.com/jiazhe868/SubMIT](https://github.com/jiazhe868/SubMIT)) to this earthquake, with its
default settings and our own downloads. It then compares the result with:
1. the results Zhe Jia reports for this earthquake in the SubMIT README and in PITFALLS D4 (numbers
   quoted in his text; his data and run files are not available to us);
2. our WISP finite fault (nb30);
3. the USGS finite fault.
"""

FINDINGS = """
## Key findings

SubMIT v3 was run three times on this earthquake:
- **default:** SubMIT's own settings;
- **wide box:** a wider search box;
- **S6:** the wide box plus the P waves of 6 stations that SubMIT's noise rule had dropped.

All three runs select 3 subevents. Section 11 draws the wide-box run, because it passes all six checks
with the fewest changes. Every number below is computed in this notebook (sections 9–11 and the
summary).

1. **The main burst agrees with both finite faults.**
   - SubMIT's last and largest subevent, E3, carries about half the moment (Mw 7.26). In every run it
     is a 5-s pulse at 48.8–49.3 s after the origin, 99 km deep.
   - The finite faults' main bursts peak at 51.3 s (USGS, high slip at 99 km depth) and 55.3 s (WISP,
     103 km).
   - In the two runs that pass every check, E3 is 51–59 km to the south-west along strike. That is
     on the USGS high-slip patch (49 km); WISP's patch is at 33 km.
2. **The beginning does not agree.**
   - By 35 s after the origin, SubMIT has released 27–49% of its moment (depending on the run), the
     USGS model 19% and WISP 0%.
   - The W-phase centroid time, 33.8 s, is the average time of the moment release, not its start.
     SubMIT's average (38.0–39.7 s) is the closest to it; the USGS average is 44.5 s and WISP's is
     50.4 s.
   - WISP is late because nb30 started its rupture at the W-phase centroid time.
   - Caveat: SubMIT's early moment is in its two least certain subevents. E1's duration is poorly
     converged (R-hat 1.77 in the default run), and E2 moves between runs.
3. **SubMIT puts the main burst on the USGS fault plane, not on ours.**
   - The two planes have the same orientation but lie 23 km apart: nb30 put WISP's through the
     W-phase centroid, and the USGS put theirs through their relocated hypocentre.
   - SubMIT measures positions from the reviewed hypocentre, where it fixes E1; that point is itself
     6 km from the USGS plane and 29 km from ours.
   - In both runs that pass every check, E3 is 17–19 km off the WISP plane (95% ranges 5–33 km) and
     4–6 km from the USGS plane (both 95% ranges include zero).
   - So, if the rupture began at the reviewed hypocentre, its main burst was on the USGS plane. Ours
     sits where nb30 anchored it, the same anchoring as in point 2.
4. **E2 is not located.** It carries about a fifth of the moment, but its time (32–39 s) and its
   position along strike (4–40 km) change between runs. In every run it sits near the top of SubMIT's
   depth grid (61 km).
5. **Against the results Zhe Jia reports, the structure is the same:** a long, weak E1 at the
   hypocentre and a short burst at 49–50 s to the south-west. He selects 2 subevents, with 3 tied; we
   select 3, and the extra one is E2.
6. **Two SubMIT defaults mattered here, and both are fixed by the deviation runs.**
   - The search box was too small: in the default run, E3 sits on its edge, and SubMIT's own check
     tests only the time bound.
   - The noise rule drops stations with good P but weak SH, including II.RPN and IU.RAR in the
     rupture direction.
"""

S4_TEXT = """
## 8. Comparison with the results Zhe Jia reports for this earthquake (ROADMAP S4)

Zhe Jia used this earthquake while developing v3, after a group of users reported problems with v2 on
it. Two passages of his repository give numbers from his own reruns (the earlier v2 runs it mentions
were made by those users):

- **PITFALLS D4** reran the pipeline once the centroid range was doubled automatically (16 ranks,
  two seeds):
  - the range became 61 s, and the 1-subevent centroid moved to 49.5 s;
  - both seeds select 2 subevents, with L-curves 1.955, 1.236, 1.190, 1.178, 1.186;
  - E1 is long (24–27 s), centred at 28–31 s, Mw 7.34, at the epicentre with its depth free;
  - E2 is short (5 s), 41 km to the south-west at 50 s, Mw 7.31–7.32;
  - total Mw 7.45.
- **README "What changed in v3"** gives the final rules (E1 fixed at the hypocentre, D6; mechanism
  prior, B4; one search with 32 ranks): 2 subevents, tied with 3, with E1 at 116 km at 25.7 s and E2
  34 km to the south-south-west at 49.9 s.

His data set is not ours. He downloaded through Wilber; we went through FDSN on another day, and the
SNR rule then kept a different set of stations. So the misfits cannot be compared, and only the
structure is expected to agree. "Agreement" below means the same number of subevents, the same
sequence and timing, and the same direction of the late subevent.
"""

S5_TEXT = """
## 9. Comparison with the WISP and USGS finite faults (ROADMAP S5)

Three questions, each with its own figure:

- **When** was the moment released? Moment-rate functions on one time axis.
- **Where**? A map and a depth section along strike.
- **With what mechanism**? Kagan angles.

The WISP moment-rate function is shifted by the W-phase centroid time, and the USGS one by its own
origin time. Both offsets were read from their files in section 0.

The SubMIT moment-rate function is the sum of its Gaussian pulses. Each pulse is rebuilt from the
best model and scaled by the moment of its tensor.
"""

DEV_TEXT = """
## 10. Deviation runs: a wider search box, and the P waves of the SH-rejected stations

Both runs below **deviate from SubMIT's defaults on purpose**, each for a reason found in the default
run. They use one copy of SubMIT, `~/works/SubMIT_v3_dev`. With no variable set it behaves as
upstream, and its `git diff` holds exactly two lines; each line makes a fixed setting adjustable:

- `step2_prepare_inversions.sh` passes `--buffer ${SUBMIT_PRIOR_BUFFER:-30}` to `caldens.py`.
  Upstream step 2 never passes this option, so the default of 30 km always applies.
- `select/selectSNR.pl` reads the SH threshold from `SUBMIT_SH_SNR_MIN`. The default is 3.0 dB, as
  upstream.

The runs:

1. **Wide box** (`SUBMIT_PRIOR_BUFFER=60`). Only 5 aftershocks were usable, so SubMIT's spatial prior
   is a uniform box: their extent plus 30 km. That box ends 33 km south of the epicentre. The
   default run put its late subevent on that edge, while both finite faults have their largest slip
   10–15 km further south (sections 4 and 9). This is Zhe Jia's own D4 lesson applied to space
   instead of time: widen what the model leans on. The buffer is doubled, as D4 doubles the time
   range.
2. **S6** (wide box + `SUBMIT_SH_SNR_MIN=-1e9` + `s6_drop_weak_sh.sh`). Step 1 keeps the stations
   whose SH failed the 3-dB test, and the script then deletes those SH records. These stations
   therefore add P only; the SH rule is unchanged. Of the 7 stations, 6 also pass SubMIT's later P
   screen in step 2 (P displacement SNR of at least 5.5); MN.RTC does not (0.8). The 6 include II.RPN
   and IU.RAR in the south-west, the rupture direction, and close the P gap from 74° to 47°.

Everything else is the default pipeline, from step 1 on.
"""

RUPT_TEXT = """
## 11. The rupture process: SubMIT, WISP and USGS on the same axes

This section shows how the three models release moment in space and time, on one time axis (seconds
after the reviewed origin) and on one set of fault coordinates: distance along strike 226° from the
reviewed epicentre (positive to the south-west) and depth.

- **Finite faults.** Both are rebuilt subfault by subfault from their own files: WISP's
  `Solution.txt` and the USGS `basic_inversion.param`, which has the same format. Each subfault
  releases its moment in a pulse that rises over `t_ris` and falls over `t_fal` (half cosines),
  starting at its rupture time. As in WISP's own code, the pulse is then spread over the time the
  rupture front takes to cross the subfault. The first cell checks that the sum over the subfaults
  reproduces each model's published moment-rate function.
- **SubMIT.** Each subevent is its Gaussian pulse, placed at the positions of its gated ensemble, so
  the spread shows how well its position is known. E1 is fixed at the hypocentre, so it is a point.
- **The SubMIT run shown is the {run} run.** It passes all six checks of section 4 and changes only
  the search box; the default run fails one check (E3 on the edge of the box). S6 also passes all six,
  but changes two things. Where its answer differs (E2), section 10 and 11.4 show it.
"""

CLOSING = """
### Reproducing this notebook

1. Data:
   `python scripts/fetch_submit_wilber.py --eventid us6000tjl2 --label 2026-08-10-mww74-colombia --out <run>`.
2. SubMIT:
   - `source <run>/submit_env.sh`
   - `~/works/SubMIT_v3/submit prepare <run>`
   - `~/works/SubMIT_v3/submit run <run>`

   `prepare` takes a few minutes; `run` took 3.0–3.3 h for each of the three runs here, with 16 ranks
   on 4 CPUs.
3. This notebook: `python scripts/build_nb33_colombia_submit.py`, then execute it with the `seis`
   kernel.
"""
