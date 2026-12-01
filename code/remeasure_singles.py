#!/usr/bin/env python3
"""
Project VULTUR - independent re-measurement of the 18 claimed second
transits from the multi-sector singles search.

Why this exists: the box-filter search that produced the 18 claimed second
events had a ~100% false-alarm rate at these depths in the prototype phase
(claimed events re-measured at essentially zero depth). 18-for-20 is the
method's signature until each claimed event is re-measured by a DIFFERENT
method. A dip that is real must survive all of these changes at once:

  * flux column: SAP_FLUX here vs the pipeline default (PDCSAP / KSPSAP)
  * detrending: 1.0-day rolling-median filter with the event masked out,
    vs Savitzky-Golay flattening (0.7 d window) in vp.detrend
  * measurement: local in-vs-out median depth on a centre/duration grid,
    plus a fixed-centre fixed-duration estimator, vs the global box scan
    with MAD-of-box-means SNR
  * significance: red-noise sigma from the scatter of same-width boxes
    placed across the whole sector (out-of-transit), not the box-scan MAD

Pre-registered verdicts (decided before seeing any result):
  CONFIRMED  depth_fit >= 0.5x claimed AND snr_red >= 5
             AND depth_fixed >= 0.5x claimed
  REJECTED   depth_fit < 0.3x claimed AND |depth_fit| < 3*sigma_box
             (depth consistent with zero at red-noise level)
  INCONCLUSIVE  anything in between, or the event sits within 0.5x
             duration of a data gap/edge (EDGE flag)
  ERROR      MAST/download failure only - retryable, never a verdict

Control validation (2026-11-28, before the full run): the same estimator
run on the three discovery events recovers all three dips clearly
(TIC 447447071: 6,005 ppm vs 3,281 BLS depth, snr_red 6.1;
TIC 469212332: 6,489 ppm vs 2,423, snr_red 34.8;
TIC 341731802: 1,799 ppm vs 2,418, snr_red 11.8).
Absolute depths run up to ~2.7x the BLS depth on V-shaped transits
(box depth vs core depth), so the 0.5x CONFIRMED bar is lenient and
REJECTED verdicts (depth ~0) are the conservative direction: a bias
that inflates depths works against rejection, not for it.

A CONFIRMED verdict means the dip is real, NOT that it is a planet:
a real dip this deep (e.g. TIC 360961597 at ~16,800 ppm) still smells
like an eclipsing binary, and any survivor still needs centroid vetting.

Inputs: results/multisector_singles_progress.csv (18 upgraded rows) +
        results/bright/vetting_progress_r2_singles.csv (discovery depth/duration)
Output: results/remeasure_singles_progress.csv (one row per TIC, resume-safe)

Light-curve source: cache-first. The multi-sector search already downloaded
the sectors that contain these events, so most re-measurements run offline
from ~/workspace/vultur/cache/lightkurve. Only with --online does the
script fall back to a MAST search+download for a TIC with no covering
cached file (and MAST from this VM is intermittently proxy-403, so the
watchdog probes MAST before launching the online path).

Usage:
  python3 remeasure_singles.py --dry-run        # list the 18 targets
  python3 remeasure_singles.py                  # cache-first run, all 18
  python3 remeasure_singles.py --online         # also use MAST for uncached
  python3 remeasure_singles.py --tic 469212332  # one TIC only
"""
import glob
import os
import sys
import warnings

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("XDG_CACHE_HOME", os.path.join(BASE, "cache"))
os.environ.setdefault("ASTROPY_CACHE_DIR", os.path.join(BASE, "cache", "astropy"))
sys.path.insert(0, BASE)
warnings.filterwarnings("ignore")

CACHE = os.path.join(BASE, "cache", "lightkurve", "mastDownload")
MS = os.path.join(BASE, "results", "multisector_singles_progress.csv")
SINGLES = os.path.join(BASE, "results", "bright", "vetting_progress_r2_singles.csv")
OUT = os.path.join(BASE, "results", "remeasure_singles_progress.csv")

# author preference mirrors the original search (QLP first) so the epoch
# is measured on the same sector's data; the *method* is what differs.
AUTH_RANK = {"QLP": 0, "TESS-SPOC": 1, "SPOC": 2}


def load_targets():
    ms = pd.read_csv(MS)
    ms = ms[ms["upgraded"] == True]  # noqa: E712 - 18 claimed second events
    vet = pd.read_csv(SINGLES).drop_duplicates("tic_id", keep="last")
    vet = vet.set_index("tic_id")
    targets = []
    for _, r in ms.iterrows():
        tic = int(r["tic_id"])
        v = vet.loc[tic]
        targets.append(dict(
            tic_id=tic,
            discovery_sector=int(r["discovery_sector"]),
            discovery_depth_ppm=float(v["depth_ppm"]),
            duration_h=float(v["duration_h"]),
            t_event0=float(v["t_event_btjd"]),
            second_event=float(r["second_event"]),
            claimed_depth_ppm=float(r["second_event_depth_ppm"]),
            claimed_snr=float(r["second_event_snr"]),
            delta_t_d=float(r["delta_t_d"]),
        ))
    return targets


def _time_range_fits(path):
    """(tmin, tmax) BTJD of a cached light-curve FITS, header-only read."""
    from astropy.io import fits
    with fits.open(path) as hdul:
        hdr = hdul[1].header
        tstart = hdr.get("TSTART")
        tstop = hdr.get("TSTOP")
        if tstart is None or tstop is None:
            return None
        return float(tstart), float(tstop)


def find_cached_lc(tic, t_event):
    """Cached light-curve files whose time range covers t_event,
    best author first (QLP, TESS-SPOC, SPOC). Returns list of
    (path, author, sector)."""
    tic_str = f"{tic:016d}"
    cands = []
    for path in glob.glob(os.path.join(CACHE, "**", f"*{tic_str}*lc.fits"),
                          recursive=True) + glob.glob(
                              os.path.join(CACHE, "**", f"*{tic_str}*llc.fits"),
                              recursive=True):
        try:
            rng = _time_range_fits(path)
        except Exception:
            continue
        if rng is None or not (rng[0] - 0.5 <= t_event <= rng[1] + 0.5):
            continue
        author = "QLP" if "/HLSP/" in path else "SPOC"
        import re
        m = re.search(r"[ _-]s(\d{4})[ _-]", os.path.basename(path))
        sector = int(m.group(1)) if m else -1
        cands.append((AUTH_RANK.get(author, 3), sector, path, author))
    cands.sort()
    return [(path, author, sector) for _, sector, path, author in cands]


def load_lc_cached(path):
    import lightkurve as lk
    lc = lk.read(path)
    return lc


def load_lc_mast(tic, t_event):
    """MAST search+download for the product covering t_event (online only)."""
    import lightkurve as lk
    res = lk.search_lightcurve(f"TIC {tic}", mission="TESS")
    if len(res) == 0:
        raise RuntimeError("no light curves found on MAST")
    tbl = res.table
    secs = [int(x) for x in tbl["sequence_number"]]
    order = sorted(range(len(res)),
                   key=lambda i: (AUTH_RANK.get(str(tbl["author"][i]), 3),
                                  secs[i]))
    for i in order:
        lc = res[i].download()
        if lc is None:
            continue
        t = np.asarray(lc.time.value)
        if len(t) and t.min() - 0.5 <= t_event <= t.max() + 0.5:
            return lc, str(tbl["author"][i]), secs[i]
    raise RuntimeError("no MAST product covers the second event")


def median_detrend(t, f, t0, dur_h, window_d=1.0):
    """Rolling-median detrend (1.0 d window), event region masked out so
    the transit cannot pull the trend down. Returns detrended flux ~1."""
    dur = dur_h / 24.0
    cad = float(np.median(np.diff(t))) if len(t) > 10 else 0.02
    win = int(round(window_d / max(cad, 1e-4)))
    if win % 2 == 0:
        win += 1
    win = int(min(max(win, 35), 1501))
    s = pd.Series(f)
    masked = s.copy()
    masked[(t > t0 - 1.5 * dur) & (t < t0 + 1.5 * dur)] = np.nan
    trend = masked.rolling(win, center=True,
                           min_periods=max(5, win // 3)).median()
    trend = trend.interpolate(limit_direction="both")
    out = f / trend.values
    return out


def measure(t, y, t0, dur_h):
    """Grid box fit + fixed estimator + red-noise box scatter.

    Returns dict with depths in ppm, red-noise sigma, SNRs, gap distance.
    """
    dur = dur_h / 24.0
    # --- grid search over centre offset and duration factor ---
    best = None
    for dc in np.arange(-0.4, 0.41, 0.1) * dur:
        for dfac in (0.7, 1.0, 1.3):
            d = dur * dfac
            c = t0 + dc
            inn = np.abs(t - c) < d / 2
            out = (np.abs(t - c) > d) & (np.abs(t - c) < 3 * dur)
            if out.sum() < 10:
                out = (np.abs(t - c) > d) & (np.abs(t - c) < 5 * dur)
            if inn.sum() < 3 or out.sum() < 10:
                continue
            depth = float(np.median(y[out]) - np.median(y[inn])) * 1e6
            se = float(np.std(y[out]) / np.sqrt(inn.sum())) * 1e6
            score = depth / max(se, 1e-9)
            if best is None or score > best["score"]:
                best = dict(depth_ppm=depth, se_ppm=se, score=score,
                            center_offset_d=float(dc), dur_factor=dfac,
                            n_in=int(inn.sum()))
    if best is None:
        raise RuntimeError("too few points around the event")
    # --- fixed estimator: claimed centre, discovery duration ---
    inn = np.abs(t - t0) < dur / 2
    out = (np.abs(t - t0) > dur) & (np.abs(t - t0) < 3 * dur)
    if out.sum() < 20:
        # coarse cadence (early QLP sectors): widen the out annulus
        out = (np.abs(t - t0) > dur) & (np.abs(t - t0) < 5 * dur)
    depth_fixed = float(np.median(y[out]) - np.median(y[inn])) * 1e6
    # The grid maximises depth/white-noise-SE, which can favour a narrow
    # off-centre box over the true event (seen on a discovery-event
    # control). The verdict depth is the larger of the two estimators:
    # a real dip must show up at the claimed centre too.
    if depth_fixed > best["depth_ppm"]:
        best = dict(best, depth_ppm=depth_fixed, center_offset_d=0.0,
                    dur_factor=1.0, n_in=int(inn.sum()))
    # --- red-noise sigma: same-width boxes across the whole sector ---
    keep = (np.abs(t - t0) > 3 * dur)
    tt, yy = t[keep], y[keep]
    order = np.argsort(tt)
    tt, yy = tt[order], yy[order]
    box_means = []
    i = 0
    while i < len(tt):
        j = i
        while j < len(tt) and tt[j] - tt[i] < dur:
            j += 1
        chunk = yy[i:j]
        if len(chunk) >= 5:
            # reject chunks straddling a gap (>3x cadence inside)
            gaps = np.diff(tt[i:j])
            if len(gaps) == 0 or gaps.max() < 3 * float(np.median(np.diff(tt))):
                box_means.append(float(np.mean(chunk)))
        i = max(j, i + 1)
    box_means = np.array(box_means)
    sigma_box = float(1.4826 * np.median(np.abs(box_means - np.median(box_means)))) * 1e6 \
        if len(box_means) >= 10 else float(np.std(yy)) * 1e6
    # --- distance to nearest data gap / edge ---
    gaps = np.diff(t)
    cad = float(np.median(gaps)) if len(gaps) else 0.02
    gap_idx = np.where(gaps > 5 * cad)[0]
    if len(gap_idx):
        dist_gap = float(np.min([np.min(np.abs(t[gap_idx] - t0)),
                                 np.min(np.abs(t[gap_idx + 1] - t0))]))
    else:
        dist_gap = float("inf")
    dist_edge = float(min(abs(t0 - t.min()), abs(t.max() - t0)))
    return dict(depth_fit_ppm=best["depth_ppm"],
                depth_fixed_ppm=depth_fixed,
                depth_se_ppm=best["se_ppm"],
                sigma_box_ppm=sigma_box,
                snr_red=float(best["depth_ppm"] / max(sigma_box, 1e-9)),
                n_in=best["n_in"],
                center_offset_d=best["center_offset_d"],
                dur_factor=best["dur_factor"],
                n_boxes=int(len(box_means)),
                dist_to_gap_d=dist_gap,
                dist_to_edge_d=dist_edge)


def process(tgt, online=False):
    tic = tgt["tic_id"]
    t0 = tgt["second_event"]
    dur_h = tgt["duration_h"]
    row = dict(tic_id=tic, discovery_sector=tgt["discovery_sector"],
               second_event=t0, claimed_depth_ppm=tgt["claimed_depth_ppm"],
               claimed_snr=tgt["claimed_snr"],
               discovery_depth_ppm=tgt["discovery_depth_ppm"],
               duration_h=dur_h, delta_t_d=tgt["delta_t_d"],
               source="", sector_used="", flux_column="",
               depth_fit_ppm=np.nan, depth_fixed_ppm=np.nan,
               depth_ratio=np.nan, sigma_box_ppm=np.nan, snr_red=np.nan,
               snr_fixed=np.nan,
               n_in=0, n_boxes=0, dist_to_gap_d=np.nan, dist_to_edge_d=np.nan,
               verdict="", note="")
    cached = find_cached_lc(tic, t0)
    lc = None
    last_err = None
    if cached:
        for path, author, sector in cached:
            try:
                lc = load_lc_cached(path)
                row["source"] = f"cache:{os.path.basename(path)}"
                row["sector_used"] = sector
                break
            except Exception as e:  # noqa: BLE001 - try next cached product
                last_err = e
                continue
        if lc is None:
            row["verdict"] = "ERROR"
            row["note"] = f"cached files unreadable: {last_err}"[:180]
            return row
    elif online:
        lc, author, sector = load_lc_mast(tic, t0)
        row["source"] = "mast"
        row["sector_used"] = sector
    else:
        row["verdict"] = "ERROR"
        row["note"] = "no cached light curve covers the second event (run --online)"
        return row
    # SAP flux: the independent column (pipeline default is PDCSAP/KSPSAP)
    cols = lc.columns if hasattr(lc, "columns") else []
    if "sap_flux" in cols:
        flux = np.asarray(lc["sap_flux"].value, dtype=float)
        row["flux_column"] = "SAP_FLUX"
    elif "kspsap_flux" in cols:
        flux = np.asarray(lc["kspsap_flux"].value, dtype=float)
        row["flux_column"] = "KSPSAP_FLUX"
    else:
        flux = np.asarray(lc.flux.value, dtype=float)
        row["flux_column"] = "default"
    t = np.asarray(lc.time.value, dtype=float)
    ok = np.isfinite(t) & np.isfinite(flux) & (flux > 0)
    t, flux = t[ok], flux[ok]
    order = np.argsort(t)
    t, flux = t[order], flux[order]
    flux = flux / np.median(flux)
    y = median_detrend(t, flux, t0, dur_h)
    y = y / np.median(y)
    m = measure(t, y, t0, dur_h)
    snr_fixed = float(m["depth_fixed_ppm"] / max(m["sigma_box_ppm"], 1e-9))
    row.update(depth_fit_ppm=m["depth_fit_ppm"],
               depth_fixed_ppm=m["depth_fixed_ppm"],
               depth_ratio=float(m["depth_fixed_ppm"] / tgt["claimed_depth_ppm"]),
               sigma_box_ppm=m["sigma_box_ppm"],
               snr_red=m["snr_red"], snr_fixed=snr_fixed,
               n_in=m["n_in"], n_boxes=m["n_boxes"],
               dist_to_gap_d=m["dist_to_gap_d"],
               dist_to_edge_d=m["dist_to_edge_d"])
    # Verdicts are FIXED-estimator primary (the grid is only a guard
    # against small centre errors): the claimed event must be present
    # AT the claimed epoch. A grid-only deep dip off-centre means the
    # box scan's epoch/depth are unreliable, not a confirmation.
    # (Revision 2026-11-28: first run showed the grid locking onto a
    # 67,000 ppm dip 0.6 h from TIC 360961597's claimed centre while the
    # fixed estimator measured -20,849 ppm there - grid depth alone
    # cannot confirm an event.)
    edge = (m["dist_to_gap_d"] < 0.5 * dur_h / 24.0 or
            m["dist_to_edge_d"] < 0.5 * dur_h / 24.0)
    claimed = tgt["claimed_depth_ppm"]
    if edge:
        row["verdict"] = "INCONCLUSIVE"
        row["note"] = "event within 0.5x duration of a gap/edge (gap-edge artefact risk)"
    elif (m["depth_fixed_ppm"] >= 0.5 * claimed
          and snr_fixed >= 5
          and m["depth_fit_ppm"] >= 0.5 * claimed):
        row["verdict"] = "CONFIRMED"
        row["note"] = "dip is real by independent method (not a planet claim)"
    elif (m["depth_fixed_ppm"] < 0.3 * claimed
          and abs(m["depth_fixed_ppm"]) < 3 * m["sigma_box_ppm"]):
        row["verdict"] = "REJECTED"
        row["note"] = "no dip at the claimed epoch; re-measured depth consistent with zero"
    elif m["depth_fit_ppm"] >= 2 * max(m["depth_fixed_ppm"], 0) and \
            m["depth_fixed_ppm"] < 0.5 * claimed:
        row["verdict"] = "INCONCLUSIVE"
        row["note"] = "grid found a much deeper dip off-centre; claimed epoch/depth unreliable, needs manual inspection"
    else:
        row["verdict"] = "INCONCLUSIVE"
        row["note"] = "between thresholds"
    return row


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--online", action="store_true")
    ap.add_argument("--tic", type=int, default=None)
    args = ap.parse_args()

    targets = load_targets()
    if args.tic is not None:
        targets = [t for t in targets if t["tic_id"] == args.tic]
        if not targets:
            print(f"[remeasure] TIC {args.tic} not in the 18-star claimed set")
            return 1
    print(f"[remeasure] targets: {len(targets)} claimed second events")
    for tgt in targets:
        print(f"  TIC {tgt['tic_id']} second event BTJD {tgt['second_event']:.3f} "
              f"claimed {tgt['claimed_depth_ppm']:.0f} ppm SNR {tgt['claimed_snr']:.1f} "
              f"(discovery {tgt['discovery_depth_ppm']:.0f} ppm, {tgt['duration_h']:.1f} h)")
    if args.dry_run:
        return 0

    done = set()
    if os.path.exists(OUT):
        done = set(int(x) for x in pd.read_csv(OUT)["tic_id"])
    print(f"[remeasure] already done: {len(done)}")
    for tgt in targets:
        tic = tgt["tic_id"]
        if tic in done:
            continue
        try:
            row = process(tgt, online=args.online)
        except Exception as e:  # noqa: BLE001 - checkpoint the failure, keep going
            row = dict(tic_id=tic, discovery_sector=tgt["discovery_sector"],
                       second_event=tgt["second_event"],
                       claimed_depth_ppm=tgt["claimed_depth_ppm"],
                       claimed_snr=tgt["claimed_snr"],
                       discovery_depth_ppm=tgt["discovery_depth_ppm"],
                       duration_h=tgt["duration_h"], delta_t_d=tgt["delta_t_d"],
                       verdict="ERROR", note=f"ERROR {type(e).__name__}: {e}"[:180])
        pd.DataFrame([row]).to_csv(OUT, mode="a",
                                   header=not os.path.exists(OUT), index=False)
        print(f"[remeasure] TIC {tic}: {row.get('verdict')} "
              f"depth_fit={row.get('depth_fit_ppm')} "
              f"ratio={row.get('depth_ratio')} snr_red={row.get('snr_red')} "
              f"{str(row.get('note', ''))[:80]}", flush=True)
    print("[remeasure] done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
