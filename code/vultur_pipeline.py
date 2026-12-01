#!/usr/bin/env python3
"""
Project VULTUR - prototype exoplanet transit scan of the public TESS archive.

Hunts for uncatalogued transiting exoplanet candidates in public TESS light
curves (MAST / lightkurve). Two modes:

  control : re-detect KNOWN planets/TOIs to validate the pipeline end to end.
  scan    : scan a sample of TIC stars that have NO TOI entry and NO confirmed
            planet, flag periodic (BLS) and single-transit candidates, and
            cross-match every flag against the NASA Exoplanet Archive.

All data is public (NASA Exoplanet Archive TAP + MAST). No accounts/keys.

Usage:
  python vultur_pipeline.py control [--n-controls 8]
  python vultur_pipeline.py scan --sector-agnostic --sample-size 1600 \
      --workers 4 --snr-periodic 8 --sde-min 6 --snr-single 9

Outputs (under --outdir):
  control_results.csv, scan_progress.csv (incremental), candidates.csv,
  scan_summary.json
"""
import os, sys, json, argparse, warnings, traceback, signal
from contextlib import contextmanager

# Keep all caches inside the project directory.
BASE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("XDG_CACHE_HOME", os.path.join(BASE, "cache"))
os.environ.setdefault("ASTROPY_CACHE_DIR", os.path.join(BASE, "cache", "astropy"))
try:
    import lightkurve as lk
    try:
        lk.conf.cache_dir = os.path.join(BASE, "cache", "lightkurve")
    except Exception:
        pass
except Exception:
    lk = None

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

DATA = os.path.join(BASE, "data")


class Timeout(Exception):
    pass


@contextmanager
def time_limit(seconds):
    """Raise Timeout after `seconds` (SIGALRM; main thread / forked workers)."""
    def handler(signum, frame):
        raise Timeout(f"exceeded {seconds}s")
    old = signal.signal(signal.SIGALRM, handler)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)

# ---------------------------------------------------------------- catalogues
def load_catalogs():
    toi = pd.read_csv(os.path.join(DATA, "toi_catalog.csv"))
    conf = pd.read_csv(os.path.join(DATA, "confirmed_planets.csv"))
    toi_tics = set(pd.to_numeric(toi["tid"], errors="coerce").dropna().astype(int))
    conf_tics = set()
    for v in conf["tic_id"].dropna().astype(str):
        digits = "".join(ch for ch in v if ch.isdigit())
        if digits:
            conf_tics.add(int(digits))
    return toi, conf, toi_tics, conf_tics


# ---------------------------------------------------------------- light curve handling
def get_lightcurve(tic, authors=("SPOC", "QLP", "TESS-SPOC")):
    """Download one sector of TESS light curve for a TIC id. Returns (lc, author, sector)."""
    last_err = None
    for author in authors:
        try:
            with time_limit(240):
                res = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author=author)
                if len(res) == 0:
                    continue
                # Prefer 2-min SPOC; otherwise first (earliest) entry.
                sub = res[0]
                lc = sub.download()
            if lc is None:
                continue
            sector = None
            try:
                sector = int(res.table[0]["sequence_number"])
            except Exception:
                pass
            return lc, author, sector
        except Exception as e:  # network hiccups etc.
            last_err = e
            continue
    raise RuntimeError(f"no light curve for TIC {tic}: {last_err}")


def detrend(lc, window_days=0.7):
    """Return flattened, normalised light curve (time in days, flux ~1).

    Savitzky-Golay window of `window_days` (converted to points from the
    median cadence). Calibrated on controls: longer windows leave stellar
    spot modulation in active stars' curves, which BLS then fits as spurious
    long periods; the pipeline searches two windows and keeps the best.
    """
    lc = lc.remove_nans()
    t = np.asarray(lc.time.value)
    if len(t) > 10:
        cadence_d = float(np.median(np.diff(t)))
    else:
        cadence_d = 0.02
    win = int(round(window_days / max(cadence_d, 1e-4)))
    if win % 2 == 0:
        win += 1
    win = int(min(max(win, 35), 1501))
    try:
        flat = lc.flatten(window_length=win, polyorder=2, niters=3, sigma=3)
    except Exception:
        flat = lc.flatten(window_length=101, polyorder=2, niters=3, sigma=3)
    flat = flat.remove_outliers(sigma=6)
    flat = flat.remove_nans()
    return flat


# ---------------------------------------------------------------- BLS search
def bls_search(t, y, dy, baseline):
    """Run astropy BLS. Returns dict with best period/depth/duration/SNR/SDE."""
    from astropy.timeseries import BoxLeastSquares

    cadence_days = np.median(np.diff(t))
    min_dur = max(2.2 * cadence_days, 0.03)
    durations = np.array([d for d in (0.04, 0.06, 0.09, 0.13, 0.18, 0.25, 0.33)
                          if d >= min_dur and d <= 0.4])
    if len(durations) == 0:
        durations = np.array([min_dur])
    max_period = min(baseline / 2.0, 20.0)
    if max_period <= 0.6:
        return None
    bls = BoxLeastSquares(t, y, dy)
    pg = bls.autopower(durations, minimum_period=0.6, maximum_period=max_period,
                       frequency_factor=4.0)
    power = pg.power
    i = int(np.argmax(power))
    period = float(pg.period[i])
    duration = float(pg.duration[i])
    t0 = float(pg.transit_time[i])
    depth = float(pg.depth[i])
    # SDE-like significance of the peak vs the periodogram noise.
    sde = float((power[i] - np.median(power)) / (np.std(power) + 1e-12))
    # Folded transit geometry.
    phase = ((t - t0 + 0.5 * period) % period) - 0.5 * period
    in_tr = np.abs(phase) < duration / 2.0
    n_in = int(in_tr.sum())
    n_transits = int(np.floor((t.max() - t0) / period)) + 1 if period > 0 else 0
    # Red-noise (CDPP-like) SNR: sigma_w = scatter of out-of-transit box means
    # at the transit-duration width; SNR = depth / (sigma_w / sqrt(n_transits)).
    cadence_days = float(np.median(np.diff(t)))
    w = max(int(round(duration / cadence_days)), 1)
    yv = y - 1.0
    if len(yv) > 2 * w:
        csum = np.concatenate(([0.0], np.cumsum(yv)))
        box_mean = (csum[w:] - csum[:-w]) / w
        # A box window counts as out-of-transit if its centre is out of transit.
        centres = t[w // 2: w // 2 + len(box_mean)]
        cphase = ((centres - t0 + 0.5 * period) % period) - 0.5 * period
        out_mask = np.abs(cphase) > duration * 0.75
        sigma_w = float(np.std(box_mean[out_mask])) if out_mask.sum() > 20 \
            else float(np.std(box_mean))
    else:
        sigma_w = float(np.std(y)) / np.sqrt(max(w, 1))
    snr = float(depth / (sigma_w + 1e-12) * np.sqrt(max(n_transits, 1)))
    return dict(period=period, duration_h=duration * 24.0, t0=t0,
                depth_ppm=depth * 1e6, sde=sde, snr=snr,
                n_in_transit=n_in, n_transits=n_transits)


def single_transit_search(t, y, dy):
    """Crude matched-filter hunt for ONE isolated deep box dip.

    Slides box widths of ~1.5-10 h over the detrended curve, computes dip SNR,
    then greedily keeps the best event and checks no second comparable event
    exists (which would make it periodic instead). Returns dict or None.
    """
    cadence_h = float(np.median(np.diff(t))) * 24.0
    if float(np.std(y)) <= 0:
        return None
    best = None
    yv = y - 1.0
    for width_h in (1.5, 2.5, 4.0, 6.0, 8.0):
        w = max(int(round(width_h / cadence_h)), 3)
        if w >= len(yv) // 3:
            continue
        csum = np.concatenate(([0.0], np.cumsum(yv)))
        box_mean = (csum[w:] - csum[:-w]) / w
        depth_arr = -box_mean  # positive for dips
        # Robust red-noise scale: MAD of the box-mean series itself.
        med = np.median(box_mean)
        sigma_w = 1.4826 * np.median(np.abs(box_mean - med)) + 1e-12
        snr_arr = depth_arr / sigma_w
        j = int(np.argmax(snr_arr))
        if best is None or snr_arr[j] > best["snr"]:
            best = dict(snr=float(snr_arr[j]), depth_ppm=float(depth_arr[j]) * 1e6,
                        duration_h=float(w * cadence_h), t_event=float(t[j + w // 2]),
                        width_pts=w, start_idx=j)
    if best is None:
        return None
    # Isolation check: mask out the best event, look for a second dip >= 70% of its SNR.
    mask = np.ones(len(yv), dtype=bool)
    s, w = best["start_idx"], best["width_pts"]
    mask[max(0, s - w): s + 2 * w] = False
    if mask.sum() > w * 3:
        csum = np.concatenate(([0.0], np.cumsum(np.where(mask, yv, 0.0))))
        cnt = np.concatenate(([0.0], np.cumsum(mask.astype(float))))
        box_sum = csum[w:] - csum[:-w]
        box_cnt = cnt[w:] - cnt[:-w]
        ok = box_cnt >= w * 0.9
        if ok.any():
            means = np.where(ok, box_sum / np.maximum(box_cnt, 1), 0.0)
            med = np.median(means[ok])
            sigma_w = 1.4826 * np.median(np.abs(means[ok] - med)) + 1e-12
            snr2 = (-means) / sigma_w
            if float(np.max(snr2)) > 0.7 * best["snr"]:
                best["isolated"] = False
                return best
    best["isolated"] = True
    return best


# ---------------------------------------------------------------- control mode
CONTROL_FALLBACK = [
    # (TIC, name, catalog period d) - famous deep TESS planets, used only if
    # the programmatic CP selection returns too few.
    (261136679, "WASP-121 b", 1.2749),
    (100100827, "HD 209458 b (not TESS prime)", None),
]

def run_control(n_controls, outdir):
    toi, conf, toi_tics, conf_tics = load_catalogs()
    cp = toi[(toi["tfopwg_disp"] == "CP") & (toi["pl_trandep"] > 4000) &
             (toi["pl_orbper"].between(0.6, 12)) & (toi["st_tmag"] < 11.5)].copy()
    cp = cp.sort_values("pl_trandep", ascending=False)
    picks = cp.head(n_controls)
    rows = []
    for _, r in picks.iterrows():
        tic = int(r["tid"]); cat_per = float(r["pl_orbper"]); cat_dep = float(r["pl_trandep"])
        row = dict(tic=tic, toi=r["toi"], catalog_period_d=cat_per,
                   catalog_depth_ppm=cat_dep, status="FAIL", found_period_d=np.nan,
                   period_err_pct=np.nan, found_depth_ppm=np.nan, snr=np.nan, sde=np.nan,
                   author="", sector="")
        try:
            lc, author, sector = get_lightcurve(tic, authors=("SPOC",))
            row["author"], row["sector"] = author, str(sector)
            best = None
            for wd in (0.35, 0.7):
                flat = detrend(lc, wd)
                t = np.asarray(flat.time.value); y = np.asarray(flat.flux.value)
                dy = np.asarray(flat.flux_err.value)
                dy = np.where(np.isfinite(dy) & (dy > 0), dy, np.std(y))
                res = bls_search(t, y, dy, t.max() - t.min())
                if res and (best is None or res["sde"] > best["sde"]):
                    best = res
            res = best
            if res:
                row.update(found_period_d=res["period"], found_depth_ppm=res["depth_ppm"],
                           snr=res["snr"], sde=res["sde"])
                err = abs(res["period"] - cat_per) / cat_per * 100.0
                # Also allow detection at half/double period aliases.
                err = min(err, abs(res["period"] * 2 - cat_per) / cat_per * 100.0,
                          abs(res["period"] / 2 - cat_per) / cat_per * 100.0)
                row["period_err_pct"] = err
                if err < 3.0 and res["sde"] >= 7.0 and res["snr"] >= 5.0:
                    row["status"] = "PASS"
        except Exception as e:
            row["status"] = f"ERROR: {type(e).__name__}: {e}"
        rows.append(row)
        print(f"[control] TIC {tic} TOI {r['toi']}: {row['status']} "
              f"catP={cat_per:.4f} foundP={row['found_period_d']} err%={row['period_err_pct']}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(outdir, "control_results.csv"), index=False)
    n_pass = int((df["status"] == "PASS").sum())
    print(f"[control] {n_pass}/{len(df)} controls re-detected")
    return df


# ---------------------------------------------------------------- scan mode
def sample_targets(sample_size, seed=42):
    """Pick TIC stars near the south ecliptic pole (TESS southern CVZ, sectors
    1-13 all tile this region) with no TOI and no confirmed planet."""
    from astroquery.mast import Catalogs
    toi, conf, toi_tics, conf_tics = load_catalogs()
    excluded = toi_tics | conf_tics
    print("[scan] querying TIC around south ecliptic pole ...", flush=True)
    cat = Catalogs.query_criteria(catalog="TIC", ra=[55, 125], dec=[-88, -48],
                                  Tmag=[9.0, 12.8])
    df = cat.to_pandas()
    print(f"[scan] TIC rows in region: {len(df)}", flush=True)
    df = df.rename(columns={"ID": "tic", "ra": "ra", "dec": "dec", "Tmag": "tmag"})
    df["tic"] = pd.to_numeric(df["tic"], errors="coerce")
    df = df.dropna(subset=["tic"])
    df["tic"] = df["tic"].astype(int)
    df = df[~df["tic"].isin(excluded)]
    # Prefer dwarf-ish stars when luminosity class available.
    if "lumclass" in df.columns:
        dwarfs = df[df["lumclass"].astype(str).str.upper().str.startswith("DWARF")]
        if len(dwarfs) > sample_size * 3:
            df = dwarfs
    df = df.sample(frac=1.0, random_state=seed)
    picks = df.head(sample_size)
    cols = ["tic", "ra", "dec", "tmag"] + (["Teff"] if "Teff" in df.columns else []) \
           + (["rad"] if "rad" in df.columns else [])
    return picks[cols].reset_index(drop=True)


def process_star(task):
    tic, ra, dec, tmag, thresholds = task
    out = dict(tic=int(tic), ra=ra, dec=dec, tmag=tmag, status="no_lc",
               author="", sector="", n_points=0, baseline_d=0.0, err="")
    try:
        lc, author, sector = get_lightcurve(tic)
        out["author"], out["sector"] = author, str(sector)
        best = None; best_arrays = None
        for wd in (0.35, 0.7):
            flat = detrend(lc, wd)
            t = np.asarray(flat.time.value); y = np.asarray(flat.flux.value)
            dy = np.asarray(flat.flux_err.value)
            dy = np.where(np.isfinite(dy) & (dy > 0), dy, np.std(y))
            if len(t) < 200:
                continue
            r = bls_search(t, y, dy, float(t.max() - t.min()))
            if r and (best is None or r["sde"] > best["sde"]):
                best = r; best_arrays = (t, y, dy)
        if best_arrays is None:
            out["status"] = "too_few_points"
            return out, None
        t, y, dy = best_arrays
        out["n_points"] = int(len(t)); out["baseline_d"] = float(t.max() - t.min())
        out["status"] = "scanned"
        cand = None
        res = best
        duty_ok = False
        if res:
            # Physical transit duty cycle: duration must be <= 25% of period.
            duty_ok = res["duration_h"] <= 0.25 * res["period"] * 24.0
        if res and duty_ok and res["snr"] >= thresholds["snr_periodic"] \
                and res["sde"] >= thresholds["sde_min"] \
                and thresholds["depth_min"] <= res["depth_ppm"] <= thresholds["depth_max"] \
                and 0.5 <= res["duration_h"] <= 8.0 and res["n_transits"] >= 3:
            cand = dict(tic=int(tic), ra=ra, dec=dec, candidate_class="periodic",
                        period_d=res["period"], depth_ppm=res["depth_ppm"],
                        duration_h=res["duration_h"], snr=res["snr"], sde=res["sde"],
                        n_transits=res["n_transits"], t_event=res["t0"],
                        author=author, sector=str(sector), tmag=tmag)
            return out, cand
        st = single_transit_search(t, y, dy)
        if st and st.get("isolated") and st["snr"] >= thresholds["snr_single"] \
                and thresholds["depth_min"] <= st["depth_ppm"] <= thresholds["depth_max"] \
                and 1.0 <= st["duration_h"] <= 8.0:
            cand = dict(tic=int(tic), ra=ra, dec=dec, candidate_class="single_transit",
                        period_d=np.nan, depth_ppm=st["depth_ppm"],
                        duration_h=st["duration_h"], snr=st["snr"], sde=np.nan,
                        n_transits=1, t_event=st["t_event"],
                        author=author, sector=str(sector), tmag=tmag)
        return out, cand
    except Exception as e:
        out["status"] = f"error: {type(e).__name__}"
        out["err"] = str(e)[:200]
        return out, None


def run_scan(args):
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    thresholds = dict(snr_periodic=args.snr_periodic, sde_min=args.sde_min,
                      snr_single=args.snr_single, depth_min=args.depth_min,
                      depth_max=args.depth_max)
    targets = sample_targets(args.sample_size)
    targets.to_csv(os.path.join(outdir, "scan_targets.csv"), index=False)
    print(f"[scan] {len(targets)} targets selected (TOI/confirmed excluded)", flush=True)

    toi, conf, toi_tics, conf_tics = load_catalogs()
    tasks = [(int(r.tic), float(r.ra), float(r.dec), float(r.tmag), thresholds)
             for r in targets.itertuples()]

    progress_path = os.path.join(outdir, "scan_progress.csv")
    cand_path = os.path.join(outdir, "candidates_raw.csv")
    done = set()
    if os.path.exists(progress_path):
        prev = pd.read_csv(progress_path, engine="python", on_bad_lines="skip")
        # Retry stars whose previous attempt died on (network) errors.
        ok = prev[~prev["status"].astype(str).str.startswith("error")]
        done = set(ok["tic"].astype(int))
        print(f"[scan] resuming: {len(done)} already processed "
              f"({len(prev) - len(ok)} errored will be retried)", flush=True)
    tasks = [t for t in tasks if t[0] not in done]

    from multiprocessing import Pool
    n_scanned = 0
    with Pool(args.workers) as pool:
        for out, cand in pool.imap_unordered(process_star, tasks, chunksize=4):
            pd.DataFrame([out]).to_csv(progress_path, mode="a",
                                       header=not os.path.exists(progress_path), index=False)
            if out["status"] == "scanned":
                n_scanned += 1
            if cand is not None:
                # Cross-match (targets were pre-filtered, but double-check).
                tic = cand["tic"]
                if tic in toi_tics:
                    cand["catalog_crossmatch"] = "IN TOI CATALOG - not a discovery"
                elif tic in conf_tics:
                    cand["catalog_crossmatch"] = "CONFIRMED PLANET HOST - not a discovery"
                else:
                    cand["catalog_crossmatch"] = "uncatalogued"
                pd.DataFrame([cand]).to_csv(cand_path, mode="a",
                                            header=not os.path.exists(cand_path), index=False)
                print(f"[scan] CANDIDATE TIC {tic} {cand['candidate_class']} "
                      f"depth={cand['depth_ppm']:.0f}ppm snr={cand['snr']:.1f} "
                      f"-> {cand['catalog_crossmatch']}", flush=True)
            if (n_scanned % 50) == 0 and n_scanned > 0:
                print(f"[scan] scanned so far this run: {n_scanned}", flush=True)

    # Final candidates.csv (uncatalogued only, sorted by SNR)
    final_cols = ["tic_id", "ra_deg", "dec_deg", "candidate_class", "period_d",
                  "depth_ppm", "duration_h", "snr", "n_transits",
                  "catalog_crossmatch", "tmag", "author", "sector", "t_event_btjd"]
    rows = []
    if os.path.exists(cand_path):
        raw = pd.read_csv(cand_path)
        for _, c in raw.iterrows():
            rows.append(dict(tic_id=int(c["tic"]), ra_deg=c["ra"], dec_deg=c["dec"],
                             candidate_class=c["candidate_class"], period_d=c["period_d"],
                             depth_ppm=c["depth_ppm"], duration_h=c["duration_h"],
                             snr=c["snr"], n_transits=c["n_transits"],
                             catalog_crossmatch=c["catalog_crossmatch"], tmag=c["tmag"],
                             author=c["author"], sector=c["sector"],
                             t_event_btjd=c["t_event"]))
    cand_df = pd.DataFrame(rows, columns=final_cols)
    if len(cand_df):
        cand_df = cand_df.sort_values("snr", ascending=False)
    cand_df.to_csv(os.path.join(outdir, "candidates.csv"), index=False)

    prog = pd.read_csv(progress_path) if os.path.exists(progress_path) else pd.DataFrame()
    summary = dict(
        targets_attempted=int(len(prog)),
        targets_scanned=int((prog["status"] == "scanned").sum()) if len(prog) else 0,
        status_counts=prog["status"].value_counts().to_dict() if len(prog) else {},
        candidates_total=int(len(cand_df)),
        candidates_uncatalogued=int((cand_df["catalog_crossmatch"] == "uncatalogued").sum()) if len(cand_df) else 0,
        periodic=int((cand_df["candidate_class"] == "periodic").sum()) if len(cand_df) else 0,
        single_transit=int((cand_df["candidate_class"] == "single_transit").sum()) if len(cand_df) else 0,
        thresholds=thresholds,
    )
    with open(os.path.join(outdir, "scan_summary.json"), "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(json.dumps(summary, indent=2, default=str))
    return summary


def main():
    ap = argparse.ArgumentParser(description="Project VULTUR prototype TESS transit scan")
    ap.add_argument("mode", choices=["control", "scan"])
    ap.add_argument("--outdir", default=os.path.join(BASE, "results"))
    ap.add_argument("--n-controls", type=int, default=8)
    ap.add_argument("--sample-size", type=int, default=1600)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--snr-periodic", type=float, default=9.0)
    ap.add_argument("--sde-min", type=float, default=7.0)
    ap.add_argument("--snr-single", type=float, default=11.0)
    ap.add_argument("--depth-min", type=float, default=400.0)
    ap.add_argument("--depth-max", type=float, default=40000.0)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    if args.mode == "control":
        run_control(args.n_controls, args.outdir)
    else:
        run_scan(args)


if __name__ == "__main__":
    main()
