#!/usr/bin/env python
"""
fetch_submit_wilber.py - build the two SubMIT downloads (teleseismic + regional) through FDSN web
services, in the layout of a Wilber 3 SAC tar archive (SubMIT README sections 7.2-7.3).

Why this script: Wilber 3 is an interactive web form that e-mails a link. SubMIT README 7.3 says
data from FDSN services work if they are arranged like a Wilber download:
  * SAC files named NET.STA.LOC.CHA.Q.YYYY.DDD.HHMMSS.SAC at the top of the event folder,
    with station coordinates, cmpaz/cmpinc, and event location/depth (km)/origin time (o) in the
    headers;
  * SACPZ responses (counts per metre of displacement) one folder down, named
    <datacenter>/SACPZ.NET.STA.LOC.CHA, with an empty location code written as "--"
    (step 1 splits that path on [_/.] and reads fields 5-8).

The requests copy README 7.2:
  teleseismic: networks _GSN + G,GE,MN,IM,CN,AU,PS ; channels BH? ; 40-90 deg ;
               5 min before to 30 min after the iasp91 P arrival of each station
  regional   : every network ; channels HN?,HH?,BH? ; 0-6.5 deg ;
               5 min before to 20 min after the origin time

Every station and channel that is not written is logged with the reason (no silent drops).
Nothing is processed here: step 1 of SubMIT (./submit prepare) does the response removal,
rotation, picks, SNR selection and decimation itself.

usage:
  python fetch_submit_wilber.py --eventid us6000tjl2 --label 2026-08-10-mww74-colombia \
         --out /path/to/eventroot            (writes eventroot/IRIS/<label>.tar and
                                               eventroot/IRISloc/<label>_loc.tar)
  options: --skip-tel / --skip-loc, --dry-run (inventory and counts only, writes nothing)
"""
import argparse
import io
import json
import os
import sys
import tarfile
import urllib.request

import numpy as np
from obspy import UTCDateTime, Stream, Inventory
from obspy.clients.fdsn import Client, RoutingClient
from obspy.geodetics import gps2dist_azimuth, kilometers2degrees
from obspy.io.sac import SACTrace
from obspy.taup import TauPyModel

TEL_GSN = "_GSN"                                    # EarthScope virtual network (Wilber default)
TEL_EXTRA = "G,GE,MN,IM,CN,AU,PS"                   # README 7.2 "add other permanent networks"
TEL_DEG = (40.0, 90.0)
TEL_WIN = (-300.0, 1800.0)                          # s around the P arrival of each station
LOC_DEG = 6.5
LOC_WIN = (-300.0, 1200.0)                          # s around the origin time
OK_RATES = {500, 200, 100, 80, 50, 40, 25, 20}      # rates step 1 can decimate to 1 sps


def log(*a):
    print(*a, flush=True)


def usgs_origin(eventid):
    """Preferred origin of a USGS ComCat event (what Wilber shows for a recent event)."""
    url = f"https://earthquake.usgs.gov/fdsnws/event/1/query?eventid={eventid}&format=geojson"
    d = json.load(urllib.request.urlopen(url, timeout=60))
    p, (lon, lat, dep) = d["properties"], d["geometry"]["coordinates"]
    return dict(time=UTCDateTime(p["time"] / 1000.0), lat=lat, lon=lon, depth_km=dep,
                mag=p["mag"], magtype=p["magType"], title=p["title"], id=eventid)


def get_inventory(client, origin, network, channel, minr, maxr, t1, t2):
    try:
        return client.get_stations(network=network, channel=channel, level="response",
                                   starttime=t1, endtime=t2, latitude=origin["lat"],
                                   longitude=origin["lon"], minradius=minr, maxradius=maxr)
    except Exception as e:
        log(f"  inventory {network}: {type(e).__name__}: {str(e)[:120]}")
        return Inventory(networks=[], source="")


def first_p(model, depth_km, deg):
    arr = model.get_travel_times(source_depth_in_km=depth_km, distance_in_degree=deg,
                                 phase_list=["P", "p", "Pdiff"])
    return min(a.time for a in arr) if arr else None


def sacpz_text(inv_channel_selection):
    buf = io.StringIO()
    inv_channel_selection.write(buf, format="SACPZ")
    return buf.getvalue()


def build(client, origin, inv, windows, label, tarpath, dry_run, channels):
    """windows: {(net, sta): (t1, t2)}. Writes one tar with <label>/ SAC files + IRISDMC/SACPZ.*

    client is the FDSN federator: like Wilber, it fetches each network from the data centre that
    holds it (GE from GEOFON, ...). The station list comes from EarthScope (it knows the _GSN virtual
    network); the responses are taken from the same data centre as the waveforms."""
    bulk = []
    for (net, sta), (t1, t2) in windows.items():
        bulk.append((net, sta, "*", channels, t1, t2))
    log(f"  waveform request: {len(bulk)} stations")
    if dry_run:
        return
    try:
        rinv = client.get_stations_bulk(bulk, level="response")
        log(f"  responses from the federator: {sum(len(n) for n in rinv)} stations")
        inv = rinv + inv            # federator first; EarthScope copy only where it has none
    except Exception as e:
        log(f"  federator responses failed ({type(e).__name__}); using the EarthScope inventory")
    st = Stream()
    for i in range(0, len(bulk), 50):                       # chunks keep each request modest
        chunk = bulk[i:i + 50]
        for attempt in (1, 2, 3):
            try:
                st += client.get_waveforms_bulk(chunk)
                break
            except Exception as e:
                log(f"   chunk {i // 50}: attempt {attempt} {type(e).__name__}: {str(e)[:100]}")
    # only the channel families that were asked for (inventory = what was requested)
    wanted = {(n.code, s.code, c.location_code, c.code) for n in inv for s in n for c in s}
    st = Stream([tr for tr in st if (tr.stats.network, tr.stats.station, tr.stats.location,
                                     tr.stats.channel) in wanted])
    got = {(tr.stats.network, tr.stats.station) for tr in st}
    for k in sorted(set(windows) - got):
        log(f"   DROP {k[0]}.{k[1]}: no waveform returned")

    members = {}                                            # arcname -> bytes
    nwritten = 0
    ids = sorted({tr.id for tr in st})
    for sid in ids:
        net, sta, loc, cha = sid.split(".")
        sel = st.select(id=sid)
        t1, t2 = windows[(net, sta)]
        if len(sel) > 1:                                    # gaps/overlaps: merge only if no gap
            try:
                sel.merge(method=1, fill_value=None)
            except Exception:
                pass
            if len(sel) != 1 or np.ma.isMaskedArray(sel[0].data):
                log(f"   DROP {sid}: gaps in the window ({len(st.select(id=sid))} segments)")
                continue
        tr = sel[0]
        sr = int(round(tr.stats.sampling_rate))
        if sr not in OK_RATES or abs(tr.stats.sampling_rate - sr) > 1e-3:
            log(f"   DROP {sid}: {tr.stats.sampling_rate} sps is not a rate step 1 can decimate")
            continue
        cover = (tr.stats.endtime - tr.stats.starttime) / (t2 - t1)
        if cover < 0.9:
            log(f"   DROP {sid}: only {100 * cover:.0f}% of the requested window")
            continue
        cinv = inv.select(network=net, station=sta, location=loc, channel=cha,
                          time=tr.stats.starttime)
        try:
            ch = cinv[0][0][0]
            cinv = Inventory(networks=[cinv[0].copy()], source=inv.source)   # first copy only
            cinv[0].stations = [cinv[0][0]]
            cinv[0][0].channels = [ch]
        except IndexError:
            log(f"   DROP {sid}: no response for the record time")
            continue
        # SAC header in Wilber's form: reference = record start, origin as o, event + station info
        sac = SACTrace.from_obspy_trace(tr)
        sac.stla, sac.stlo = ch.latitude, ch.longitude
        sac.stel, sac.stdp = ch.elevation, ch.depth
        sac.cmpaz = ch.azimuth % 360.0
        sac.cmpinc = ch.dip + 90.0                          # FDSN dip -90 = up -> SAC cmpinc 0
        sac.evla, sac.evlo, sac.evdp = origin["lat"], origin["lon"], origin["depth_km"]
        sac.mag = origin["mag"]
        sac.kevnm = origin["id"][:16]
        sac.o = origin["time"] - tr.stats.starttime
        dist_m, az, baz = gps2dist_azimuth(origin["lat"], origin["lon"], ch.latitude, ch.longitude)
        sac.dist, sac.az, sac.baz = dist_m / 1000.0, az, baz
        sac.gcarc = kilometers2degrees(dist_m / 1000.0)
        sac.lcalda = False                                  # keep the geodesic values above
        t = tr.stats.starttime
        name = (f"{net}.{sta}.{loc}.{cha}.M.{t.year:04d}.{t.julday:03d}."
                f"{t.hour:02d}{t.minute:02d}{t.second:02d}.SAC")
        b = io.BytesIO()
        sac.write(b)
        members[f"{label}/{name}"] = b.getvalue()
        pz = sacpz_text(cinv)
        members[f"{label}/IRISDMC/SACPZ.{net}.{sta}.{loc or '--'}.{cha}"] = pz.encode()
        nwritten += 1
    os.makedirs(os.path.dirname(tarpath), exist_ok=True)
    with tarfile.open(tarpath, "w") as tf:
        for arc, data in sorted(members.items()):
            ti = tarfile.TarInfo(arc)
            ti.size = len(data)
            ti.mtime = int(UTCDateTime().timestamp)
            tf.addfile(ti, io.BytesIO(data))
    nsta = len({a.split("/")[-1].split(".")[1] for a in members if a.endswith(".SAC")})
    log(f"  wrote {tarpath}: {nwritten} channels from {nsta} stations")


def coverage(rows):
    az = np.sort(np.array([r[1] for r in rows]))
    gaps = np.diff(np.r_[az, az[0] + 360.0]) if len(az) else np.array([360.0])
    return gaps.max()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eventid", required=True)
    ap.add_argument("--label", required=True, help="Wilber-style label, e.g. 2026-08-10-mww74-colombia")
    ap.add_argument("--out", required=True, help="event root; tars go to OUT/IRIS and OUT/IRISloc")
    ap.add_argument("--skip-tel", action="store_true")
    ap.add_argument("--skip-loc", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    o = usgs_origin(a.eventid)
    log(f"event {o['id']}: {o['title']}  {o['time']}  lat {o['lat']} lon {o['lon']} "
        f"depth {o['depth_km']} km  {o['magtype']} {o['mag']}")
    cl = Client("EARTHSCOPE", timeout=180)
    fed = RoutingClient("earthscope-federator", timeout=180)
    model = TauPyModel("iasp91")

    if not a.skip_tel:
        log("\n== teleseismic: _GSN + " + TEL_EXTRA + ", BH?, 40-90 deg ==")
        t1, t2 = o["time"] - 600, o["time"] + 3600
        inv = get_inventory(cl, o, TEL_GSN, "BH?", *TEL_DEG, t1, t2)
        inv += get_inventory(cl, o, TEL_EXTRA, "BH?", *TEL_DEG, t1, t2)
        windows, rows = {}, []
        for n in inv:
            for s in n:
                if (n.code, s.code) in windows:
                    continue
                dm, az, _ = gps2dist_azimuth(o["lat"], o["lon"], s.latitude, s.longitude)
                deg = kilometers2degrees(dm / 1000.0)
                tp = first_p(model, o["depth_km"], deg)
                if tp is None:
                    log(f"   DROP {n.code}.{s.code}: no P at {deg:.1f} deg"); continue
                tp = o["time"] + tp
                windows[(n.code, s.code)] = (tp + TEL_WIN[0], tp + TEL_WIN[1])
                rows.append((f"{n.code}.{s.code}", az, deg))
        log(f"  inventory: {len(windows)} stations, nets {sorted({k[0] for k in windows})}, "
            f"largest azimuthal gap {coverage(rows):.0f} deg")
        build(fed, o, inv, windows, a.label, os.path.join(a.out, "IRIS", f"{a.label}.tar"), a.dry_run,
              "BH?")

    if not a.skip_loc:
        log(f"\n== regional: all networks, HN?,HH?,BH?, 0-{LOC_DEG} deg ==")
        t1, t2 = o["time"] + LOC_WIN[0], o["time"] + LOC_WIN[1]
        inv = get_inventory(cl, o, "*", "HN?,HH?,BH?", 0.0, LOC_DEG, t1, t2)
        windows = {(n.code, s.code): (t1, t2) for n in inv for s in n}
        log(f"  inventory: {len(windows)} stations, nets {sorted({k[0] for k in windows})}")
        lab = f"{a.label}_loc"
        build(fed, o, inv, windows, lab, os.path.join(a.out, "IRISloc", f"{lab}.tar"), a.dry_run,
              "HN?,HH?,BH?")


if __name__ == "__main__":
    sys.exit(main())
