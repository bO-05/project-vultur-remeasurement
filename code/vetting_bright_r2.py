#!/usr/bin/env python3
"""
Project VULTUR - Stage 2 vetting, BRIGHT SAMPLE.

Adapted from vetting.py (prototype) for the bright-sample triage shortlist.
Vets the 732 periodic flags in results/bright/vetting_shortlist_r2_periodic_snr15.csv
from results/bright/merged_candidates_all.csv. Writes ONLY to
results/bright/ (vetting_progress_r2.csv, tic_metadata_r2.csv) - the prototype
results/vetting_progress_r2.csv and results/tic_metadata_r2.csv are never touched.

Vets the raw candidates from the Stage 1 scan (results/bright/merged_candidates_all.csv) with
real diagnostics, and assigns each a disposition:

  LIKELY EB (odd/even)        odd/even transit depths differ significantly
  LIKELY EB (secondary)       significant secondary eclipse in phase scan
  LIKELY EB (depth/size)      depth implies a companion too big to be a planet
  SYSTEMATIC (epoch cluster)  single event shares its epoch with >=2 others
  SYSTEMATIC-SUSPECT          shared epoch (1 other) / gap-edge / sector-edge
  BLEND-SUSPECT               high TIC contratio or bright close neighbour
  UNCONFIRMED                 signal not reproduced on re-analysis
  SURVIVOR-PC                 passed every applicable test (planet candidate,
                              requires follow-up; NOT a discovery)

Methods
-------
Periodic: re-download the discovery sector, detrend with the pipeline's two
Savitzky-Golay windows, re-run BLS, fold at the recovered period. Odd/even and
secondary depths are measured PER TRANSIT CYCLE (mean in-window flux per
cycle, then mean/sem across cycles) so the errors include red noise.
Secondary search: phase 0.5 plus a scan over phase centres 0.08-0.92.

Single-transit: epoch clustering across all single events (chaining window
1.0 d); re-run the pipeline single-transit search to confirm the event;
measure distance to the nearest data gap / sector edge.

Blend: TIC contratio + neighbours within 2 arcmin (astroquery/MAST),
checkpointed to results/tic_metadata_r2.csv.

All vetting rows are checkpointed to results/vetting_progress_r2.csv as they
complete; re-running resumes. Final table: results/vetted_candidates.csv.
"""
import os, sys, json, warnings
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("XDG_CACHE_HOME", os.path.join(BASE, "cache"))
os.environ.setdefault("ASTROPY_CACHE_DIR", os.path.join(BASE, "cache", "astropy"))
sys.path.insert(0, BASE)
warnings.filterwarnings("ignore")

import vultur_pipeline as vp

RES = os.path.join(BASE, "results")
BRIGHT = os.path.join(RES, "bright")
META_PATH = os.path.join(BRIGHT, "tic_metadata_r2.csv")
VET_PATH = os.path.join(BRIGHT, "vetting_progress_r2.csv")
SHORTLIST_PATH = os.path.join(BRIGHT, "vetting_shortlist_r2_periodic_snr15.csv")
CAND_PATH = os.path.join(BRIGHT, "merged_candidates_all.csv")

RSUN_PER_RJUP = 9.731  # R_sun / R_jup


# ------------------------------------------------------------------ TIC meta
def fetch_tic_meta(tic, ra, dec):
    """contratio, stellar radius/Teff + neighbour stats for one TIC."""
    from astroquery.mast import Catalogs
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    out = dict(tic=int(tic), contratio=np.nan, star_rad_rsun=np.nan,
               star_teff=np.nan, n_neigh_2arcmin=0, nearest_sep_arcsec=np.nan,
               nearest_dmag=np.nan, bright_in_21arcsec="", bright_in_42arcsec="")
    coord = SkyCoord(ra, dec, unit="deg")
    reg = Catalogs.query_region(catalog="TIC", coordinates=coord,
                                radius=2.0 * u.arcmin)
    if reg is None or len(reg) == 0:
        return out
    df = reg.to_pandas()
    df["ID"] = pd.to_numeric(df["ID"], errors="coerce")
    tgt = df[df["ID"] == int(tic)]
    if len(tgt):
        r = tgt.iloc[0]
        out["contratio"] = float(r["contratio"]) if pd.notna(r.get("contratio")) else np.nan
        out["star_rad_rsun"] = float(r["rad"]) if pd.notna(r.get("rad")) else np.nan
        out["star_teff"] = float(r["Teff"]) if pd.notna(r.get("Teff")) else np.nan
        tmag0 = float(r["Tmag"])
    else:
        tmag0 = np.nan
    nb = df[df["ID"] != int(tic)].copy()
    if len(tgt) == 0:
        # Target row absent from the region result (happens for some TICs):
        # fall back to a criteria query for the target's own row.
        try:
            crit = Catalogs.query_criteria(catalog="TIC", ID=int(tic))
            if crit is not None and len(crit):
                cr = crit[0]
                out["contratio"] = float(cr["contratio"])
                out["star_rad_rsun"] = float(cr["rad"])
                out["star_teff"] = float(cr["Teff"])
                tmag0 = float(cr["Tmag"])
        except Exception:
            pass
    out["n_neigh_2arcmin"] = int(len(nb))
    if len(nb) and pd.notna(tmag0):
        c_nb = SkyCoord(nb["ra"].values, nb["dec"].values, unit="deg")
        sep = coord.separation(c_nb).arcsec
        dmag = nb["Tmag"].values - tmag0
        i = int(np.argmin(sep))
        out["nearest_sep_arcsec"] = float(sep[i])
        out["nearest_dmag"] = float(dmag[i])
        b21 = [(float(s), float(d)) for s, d in zip(sep, dmag)
               if s <= 21.0 and d <= 2.0]
        b42 = [(float(s), float(d)) for s, d in zip(sep, dmag)
               if s <= 42.0 and d <= 0.5]
        out["bright_in_21arcsec"] = ";".join(f"{s:.0f}as/dmag{d:+.2f}" for s, d in b21)
        out["bright_in_42arcsec"] = ";".join(f"{s:.0f}as/dmag{d:+.2f}" for s, d in b42)
    return out


def blend_flag(meta):
    """True if TIC data make a blend plausible enough to block SURVIVOR."""
    if pd.notna(meta.get("contratio")) and meta["contratio"] >= 1.0:
        return True, f"contratio={meta['contratio']:.2f}>=1"
    b21 = meta.get("bright_in_21arcsec")
    if isinstance(b21, str) and b21:
        return True, f"bright neighbour in 21as: {b21}"
    b42 = meta.get("bright_in_42arcsec")
    if isinstance(b42, str) and b42:
        return True, f"bright neighbour in 42as: {b42}"
    return False, ""


def _atomic_write_csv(df, path):
    """Crash-safe checkpoint write: temp file + fsync + atomic rename.

    The old code rewrote the checkpoint in place on every metadata row, so a
    VM restart landing mid-write left a truncated (often 0-byte) file and the
    next run re-fetched metadata from TIC #1. Round-2 run 7 reached 2,665 of
    2,887 TICs and still lost it all; 8 runs in 9.5 h produced zero
    dispositions. With temp+rename the visible file is always a complete
    previous version or the complete new version, never torn, and fsync makes
    the new version durable before the rename is visible.
    (Fix 2026-11-25 ~07:00 WIB; the running process already imported the
    module, so this takes effect at the next watchdog relaunch.)
    """
    tmp = path + ".tmp"
    df.to_csv(tmp, index=False)
    with open(tmp, "rb") as f:
        os.fsync(f.fileno())
    os.replace(tmp, path)
    try:
        dfd = os.open(os.path.dirname(path) or ".", os.O_RDONLY)
        try:
            os.fsync(dfd)
        finally:
            os.close(dfd)
    except OSError:
        pass


def load_meta(cands):
    """Fetch (checkpointed) TIC metadata for all candidate TICs."""
    done = {}
    if os.path.exists(META_PATH):
        try:
            prev = pd.read_csv(META_PATH)
        except pd.errors.EmptyDataError:
            prev = None
        except Exception:
            # Torn trailing line from a pre-fix kill mid-write: salvage the
            # rows that parse cleanly instead of losing the whole checkpoint.
            try:
                prev = pd.read_csv(META_PATH, engine="python",
                                   on_bad_lines="skip")
            except Exception:
                prev = None
        if prev is not None:
            for c in ("bright_in_21arcsec", "bright_in_42arcsec"):
                if c in prev.columns:
                    prev[c] = prev[c].fillna("")
            for _, r in prev.iterrows():
                # A row whose fetch failed (meta_err set) is NOT done: retry it.
                # Otherwise one blocked run would poison all 732 meta rows.
                if isinstance(r.get("meta_err"), str) and r["meta_err"].strip():
                    continue
                done[int(r["tic"])] = r.to_dict()
    rows = []
    for _, c in cands.iterrows():
        tic = int(c["tic_id"])
        if tic in done:
            rows.append(done[tic])
            continue
        try:
            with vp.time_limit(120):
                m = fetch_tic_meta(tic, float(c["ra_deg"]), float(c["dec_deg"]))
        except Exception as e:
            m = dict(tic=tic, contratio=np.nan, star_rad_rsun=np.nan,
                     star_teff=np.nan, n_neigh_2arcmin=-1,
                     nearest_sep_arcsec=np.nan, nearest_dmag=np.nan,
                     bright_in_21arcsec="", bright_in_42arcsec="",
                     meta_err=f"{type(e).__name__}: {e}"[:120])
        rows.append(m)
        _atomic_write_csv(pd.DataFrame(rows), META_PATH)
        print(f"[meta] TIC {tic} contratio={m.get('contratio')} "
              f"rad={m.get('star_rad_rsun')} neigh={m.get('n_neigh_2arcmin')}",
              flush=True)
    return {int(r["tic"]): r for r in rows}


# ------------------------------------------------------------------ LC loading
def load_sector_lc(tic, author, sector):
    """Download the exact discovery sector/author light curve (cache-aware)."""
    import lightkurve as lk
    with vp.time_limit(300):
        res = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author=author)
        if len(res) == 0:
            raise RuntimeError(f"no {author} LC for TIC {tic}")
        idx = None
        try:
            seq = [int(x) for x in res.table["sequence_number"]]
            idx = seq.index(int(sector))
        except Exception:
            idx = 0
        lc = res[idx].download()
    if lc is None:
        raise RuntimeError("download returned None")
    return lc


def folded_arrays(lc, cand_period):
    """Detrend both windows, re-run BLS, return arrays for the window whose
    recovered period is closest to the candidate period (+ the BLS result)."""
    best = None
    for wd in (0.35, 0.7):
        flat = vp.detrend(lc, wd)
        t = np.asarray(flat.time.value); y = np.asarray(flat.flux.value)
        dy = np.asarray(flat.flux_err.value)
        dy = np.where(np.isfinite(dy) & (dy > 0), dy, np.std(y))
        if len(t) < 200:
            continue
        r = vp.bls_search(t, y, dy, float(t.max() - t.min()))
        if r is None:
            continue
        rel = min(abs(r["period"] - cand_period) / cand_period,
                  abs(r["period"] * 2 - cand_period) / cand_period,
                  abs(r["period"] / 2 - cand_period) / cand_period)
        if best is None or rel < best[0]:
            best = (rel, t, y, dy, r)
    return best


# ------------------------------------------------------------------ fold tests
def per_cycle_depths(t, y, period, t0, dur_d, phase_center):
    """Mean in-window (1-flux) per transit cycle for a window of width dur_d
    centred at phase_center (cycles, 0 = transit). Returns (depths array)."""
    ph = ((t - t0) / period) % 1.0
    cyc = np.floor((t - t0) / period).astype(int)
    # distance in phase to the window centre, wrapped
    d = np.abs(ph - phase_center)
    d = np.minimum(d, 1.0 - d)
    half = 0.5 * dur_d / period
    depths = []
    for k in np.unique(cyc):
        m = (cyc == k) & (d < half)
        if m.sum() >= 2:
            depths.append(1.0 - float(np.mean(y[m])))
    return np.array(depths)


def mean_sem(a):
    if len(a) == 0:
        return np.nan, np.nan, 0
    if len(a) == 1:
        return float(a[0]), np.nan, 1
    return float(np.mean(a)), float(np.std(a, ddof=1) / np.sqrt(len(a))), len(a)


def secondary_scan(t, y, period, t0, dur_d):
    """Secondary depth at phase 0.5 and the deepest off-transit phase window.
    Returns dict with per-cycle-sem based depth + significance for both."""
    out = {}
    d05 = per_cycle_depths(t, y, period, t0, dur_d, 0.5)
    m, s, n = mean_sem(d05)
    out.update(sec05_depth_ppm=m * 1e6 if pd.notna(m) else np.nan,
               sec05_sigma=(m / s) if (pd.notna(s) and s > 0) else np.nan,
               sec05_n=n)
    best = None
    for pc in np.arange(0.08, 0.921, 0.02):
        dd = per_cycle_depths(t, y, period, t0, dur_d, float(pc))
        mm, ss, nn = mean_sem(dd)
        if pd.notna(mm) and pd.notna(ss) and ss > 0:
            sig = mm / ss
            if best is None or sig > best[1]:
                best = (float(pc), sig, mm)
    if best:
        out.update(secscan_phase=best[0], secscan_sigma=best[1],
                   secscan_depth_ppm=best[2] * 1e6)
    else:
        out.update(secscan_phase=np.nan, secscan_sigma=np.nan,
                   secscan_depth_ppm=np.nan)
    return out


def odd_even_test(t, y, period, t0, dur_d):
    """Depths of odd vs even transits (per-cycle means). If a parity has too
    few usable cycles for a scatter-based error, fall back to the pipeline's
    red-noise box scatter (sigma_w / sqrt(n_cycles)) so the test still
    returns a usable significance; the method used is recorded."""
    ph = ((t - t0) / period) % 1.0
    cyc = np.floor((t - t0) / period + 0.5).astype(int)  # cycle nearest transit
    d = np.minimum(ph, 1.0 - ph)
    half = 0.5 * dur_d / period
    depths = {}
    for k in np.unique(cyc):
        m = (cyc == k) & (d < half)
        if m.sum() >= 2:
            depths[int(k)] = 1.0 - float(np.mean(y[m]))
    odd = np.array([v for k, v in depths.items() if k % 2 == 1])
    even = np.array([v for k, v in depths.items() if k % 2 == 0])
    mo, so, no_ = mean_sem(odd)
    me, se, ne = mean_sem(even)
    res = dict(oe_depth_odd_ppm=mo * 1e6 if pd.notna(mo) else np.nan,
               oe_depth_even_ppm=me * 1e6 if pd.notna(me) else np.nan,
               oe_n_odd=no_, oe_n_even=ne, oe_diff_sigma=np.nan,
               oe_rel_diff=np.nan, oe_sigma_method="")
    if no_ >= 1 and ne >= 1 and pd.notna(mo) and pd.notna(me):
        if pd.notna(so) and pd.notna(se) and (so + se) > 0 and no_ >= 2 and ne >= 2:
            err = np.sqrt(so ** 2 + se ** 2); method = "per-cycle sem"
        else:
            # red-noise box scatter at the transit duration, out of transit
            cad = float(np.median(np.diff(t)))
            w = max(int(round(dur_d / cad)), 1)
            yv = y - 1.0
            csum = np.concatenate(([0.0], np.cumsum(yv)))
            box_mean = (csum[w:] - csum[:-w]) / w
            centres = t[w // 2: w // 2 + len(box_mean)]
            cph = ((centres - t0) / period) % 1.0
            cd = np.minimum(cph, 1.0 - cph)
            out_m = cd > 2.0 * half
            sigma_w = float(np.std(box_mean[out_m])) if out_m.sum() > 20 \
                else float(np.std(box_mean))
            err = sigma_w * np.sqrt(1.0 / max(no_, 1) + 1.0 / max(ne, 1))
            method = "box-noise fallback"
        if err > 0:
            diff = abs(mo - me)
            res["oe_diff_sigma"] = diff / err
            res["oe_rel_diff"] = diff / (0.5 * (mo + me)) if (mo + me) > 0 else np.nan
            res["oe_sigma_method"] = method
    return res


# ------------------------------------------------------------------ epoch clusters
def epoch_clusters(singles):
    """Chain single-transit events whose epochs are within 1.0 d of a
    neighbour event. Returns {tic_id: (cluster_id, cluster_size)}."""
    if singles is None or len(singles) == 0:
        return {}  # bright shortlist is periodic-only; no singles to cluster
    s = singles.sort_values("t_event_btjd").reset_index(drop=True)
    clusters = []
    cur = [0]
    for i in range(1, len(s)):
        if s.loc[i, "t_event_btjd"] - s.loc[i - 1, "t_event_btjd"] <= 1.0:
            cur.append(i)
        else:
            clusters.append(cur); cur = [i]
    clusters.append(cur)
    out = {}
    for cid, members in enumerate(clusters):
        for i in members:
            out[int(s.loc[i, "tic_id"])] = (cid, len(members))
    return out


# ------------------------------------------------------------------ vet one periodic
def vet_periodic(cand, meta):
    r = dict(tic_id=int(cand["tic_id"]), candidate_class="periodic")
    notes = []
    lc = load_sector_lc(int(cand["tic_id"]), cand["author"], cand["sector"])
    got = folded_arrays(lc, float(cand["period_d"]))
    if got is None:
        r.update(disposition="UNCONFIRMED", reason="BLS re-run returned nothing")
        return r
    rel, t, y, dy, bls = got
    r.update(period_recovered_d=bls["period"], period_match_rel=rel,
             depth_recovered_ppm=bls["depth_ppm"], snr_recovered=bls["snr"])
    if rel > 0.02:
        r.update(disposition="UNCONFIRMED",
                 reason=f"BLS period does not match candidate (rel diff {rel:.3f})")
        return r
    period, t0 = bls["period"], bls["t0"]
    dur_d = bls["duration_h"] / 24.0
    oe = odd_even_test(t, y, period, t0, dur_d)
    sec = secondary_scan(t, y, period, t0, dur_d)
    r.update(oe); r.update(sec)
    depth = float(cand["depth_ppm"])
    rad = meta.get("star_rad_rsun")
    rp_rjup = np.nan
    if pd.notna(rad) and rad and rad > 0:
        rp_rjup = RSUN_PER_RJUP * float(rad) * np.sqrt(depth / 1e6)
    r.update(implied_rp_rjup=rp_rjup)
    bflag, bwhy = blend_flag(meta)
    r["blend_flag"] = bflag
    # --- disposition, in priority order
    if pd.notna(oe["oe_diff_sigma"]) and oe["oe_diff_sigma"] >= 3.0 \
            and pd.notna(oe["oe_rel_diff"]) and oe["oe_rel_diff"] >= 0.15:
        r.update(disposition="LIKELY EB",
                 reason=f"odd/even depths differ: odd={oe['oe_depth_odd_ppm']:.0f}ppm "
                        f"even={oe['oe_depth_even_ppm']:.0f}ppm "
                        f"({oe['oe_diff_sigma']:.1f} sigma, rel diff {oe['oe_rel_diff']:.2f})")
        return r
    sec_sig = sec.get("secscan_sigma"); sec_dep = sec.get("secscan_depth_ppm")
    r["secscan_ratio"] = (sec_dep / depth) if pd.notna(sec_dep) else np.nan
    if pd.notna(sec_sig) and sec_sig >= 4.0 and pd.notna(sec_dep) \
            and sec_dep >= 0.05 * depth:
        r.update(disposition="LIKELY EB",
                 reason=f"secondary eclipse {sec_dep:.0f}ppm at phase "
                        f"{sec['secscan_phase']:.2f} ({sec_sig:.1f} sigma, "
                        f"{100.0 * sec_dep / depth:.0f}% of primary depth) - "
                        f"far deeper than any planetary occultation at this period")
        return r
    if depth > 20000 and (pd.isna(rp_rjup) or rp_rjup > 2.2):
        why = f"depth {depth:.0f}ppm (>2%)"
        if pd.notna(rp_rjup):
            why += f" implies Rp={rp_rjup:.1f} Rjup around R*={rad:.2f} Rsun"
        else:
            why += ", no stellar radius available"
        r.update(disposition="LIKELY EB", reason=why + " - too large for a planet")
        return r
    if bflag:
        r.update(disposition="BLEND-SUSPECT",
                 reason=f"photometric tests clean but TIC blend risk: {bwhy}; "
                        f"contratio={meta.get('contratio')}")
        return r
    oe_txt = f"{oe['oe_diff_sigma']:.1f} sigma" if pd.notna(oe["oe_diff_sigma"]) else "inconclusive"
    bits = [f"odd/even consistent ({oe_txt})"]
    if pd.notna(sec_dep):
        bits.append(f"deepest off-transit dip {sec_dep:.0f}ppm at phase "
                    f"{sec['secscan_phase']:.2f} ({sec_sig:.1f} sigma, "
                    f"{100.0 * sec_dep / depth:.1f}% of primary - below EB bar)")
    else:
        bits.append("no measurable off-transit dip")
    if pd.notna(rp_rjup):
        bits.append(f"implied Rp={rp_rjup:.2f} Rjup")
    bits.append(f"contratio={meta.get('contratio')}")
    r.update(disposition="SURVIVOR-PC", reason="; ".join(bits))
    return r


# ------------------------------------------------------------------ vet one single
def vet_single(cand, meta, cluster_info):
    r = dict(tic_id=int(cand["tic_id"]), candidate_class="single_transit")
    cid, csize = cluster_info
    r.update(epoch_cluster_id=cid, epoch_cluster_size=csize)
    lc = load_sector_lc(int(cand["tic_id"]), cand["author"], cand["sector"])
    # reproduce the event with the pipeline's own single-transit search
    best = None
    for wd in (0.35, 0.7):
        flat = vp.detrend(lc, wd)
        t = np.asarray(flat.time.value); y = np.asarray(flat.flux.value)
        dy = np.asarray(flat.flux_err.value)
        dy = np.where(np.isfinite(dy) & (dy > 0), dy, np.std(y))
        if len(t) < 200:
            continue
        st = vp.single_transit_search(t, y, dy)
        if st is None:
            continue
        dt_ev = abs(st["t_event"] - float(cand["t_event_btjd"]))
        if best is None or dt_ev < best[0]:
            best = (dt_ev, t, y, st)
    if best is None:
        r.update(disposition="UNCONFIRMED", reason="single-transit search returned nothing")
        return r
    dt_ev, t, y, st = best
    depth_ratio = st["depth_ppm"] / float(cand["depth_ppm"])
    reproduced = dt_ev <= 0.35 and 0.4 <= depth_ratio <= 2.5
    r.update(event_repro_dt_d=dt_ev, event_repro_depth_ratio=depth_ratio,
             event_reproduced=bool(reproduced))
    # gap / edge proximity on the flattened time base
    cad = float(np.median(np.diff(t)))
    diffs = np.diff(t)
    gap_edges = t[:-1][diffs > 5 * cad]
    tev = float(cand["t_event_btjd"]); dur_d = float(cand["duration_h"]) / 24.0
    dist_gap = float(np.min(np.abs(gap_edges - tev))) if len(gap_edges) else np.inf
    dist_edge = float(min(tev - t.min(), t.max() - tev))
    r.update(dist_to_gap_d=dist_gap, dist_to_edge_d=dist_edge)
    bflag, bwhy = blend_flag(meta)
    r["blend_flag"] = bflag
    rad = meta.get("star_rad_rsun")
    if pd.notna(rad) and rad and rad > 0:
        r["implied_rp_rjup"] = RSUN_PER_RJUP * float(rad) * np.sqrt(float(cand["depth_ppm"]) / 1e6)
    # --- disposition
    if csize >= 3:
        r.update(disposition="SYSTEMATIC",
                 reason=f"event epoch BTJD {tev:.2f} is shared with {csize - 1} other "
                        f"unrelated stars (cluster of {csize}) - spacecraft/instrument "
                        f"event, not astrophysics")
        return r
    if not reproduced:
        r.update(disposition="UNCONFIRMED",
                 reason=f"pipeline single-transit search does not reproduce the event "
                        f"(dt={dt_ev:.2f} d, depth ratio {depth_ratio:.2f})")
        return r
    if csize == 2:
        r.update(disposition="SYSTEMATIC-SUSPECT",
                 reason=f"event epoch shared with 1 other unrelated star within 1 d - "
                        f"possible common systematic; not enough evidence to promote")
        return r
    if dist_gap < dur_d:
        r.update(disposition="SYSTEMATIC-SUSPECT",
                 reason=f"event centre is {dist_gap:.2f} d from a data-gap edge "
                        f"(< 1 duration) - gap-edge artefact risk")
        return r
    if dist_edge < 0.5:
        r.update(disposition="SYSTEMATIC-SUSPECT",
                 reason=f"event is {dist_edge:.2f} d from the sector edge - "
                        f"edge artefact risk")
        return r
    if bflag:
        r.update(disposition="BLEND-SUSPECT",
                 reason=f"isolated event, reproduced, but TIC blend risk: {bwhy}; "
                        f"contratio={meta.get('contratio')}")
        return r
    r.update(disposition="SURVIVOR-PC",
             reason=f"isolated epoch (no cluster), event reproduced "
                    f"(dt={dt_ev:.2f} d, depth ratio {depth_ratio:.2f}), "
                    f"gap distance {dist_gap:.2f} d, contratio={meta.get('contratio')}")
    return r


# ------------------------------------------------------------------ driver
ALL_COLS = ["tic_id", "ra_deg", "dec_deg", "candidate_class", "period_d",
            "depth_ppm", "duration_h", "snr", "n_transits", "t_event_btjd",
            "tmag", "author", "sector", "contratio", "star_rad_rsun",
            "period_recovered_d", "period_match_rel", "depth_recovered_ppm",
            "snr_recovered", "oe_depth_odd_ppm", "oe_depth_even_ppm",
            "oe_n_odd", "oe_n_even", "oe_diff_sigma", "oe_rel_diff",
            "oe_sigma_method", "sec05_depth_ppm", "sec05_sigma", "sec05_n",
            "secscan_phase", "secscan_sigma", "secscan_depth_ppm",
            "secscan_ratio", "implied_rp_rjup", "blend_flag",
            "epoch_cluster_id", "epoch_cluster_size", "event_repro_dt_d",
            "event_repro_depth_ratio", "event_reproduced", "dist_to_gap_d",
            "dist_to_edge_d", "disposition", "reason"]


def main():
    all_cands = pd.read_csv(CAND_PATH)
    shortlist = pd.read_csv(SHORTLIST_PATH)
    want = set(int(x) for x in shortlist["tic_id"])
    cands = all_cands[all_cands["tic_id"].astype(int).isin(want)].copy()
    print(f"[vet-bright] merged={len(all_cands)} shortlist={len(want)} matched={len(cands)}", flush=True)
    assert len(cands) == len(want), "shortlist TIC missing from merged file"
    meta = load_meta(cands)
    singles = cands[cands["candidate_class"] == "single_transit"]
    clusters = epoch_clusters(singles)
    done = set()
    if os.path.exists(VET_PATH):
        prev = pd.read_csv(VET_PATH)
        # VETTING-ERROR (e.g. MAST unreachable) is retryable, not a verdict.
        done = set(int(x) for x, d in zip(prev["tic_id"], prev["disposition"])
                   if d != "VETTING-ERROR")
        print(f"[vet] resuming: {len(done)} already vetted", flush=True)
    only = [int(x) for x in sys.argv[1:]] or None
    for _, cand in cands.iterrows():
        tic = int(cand["tic_id"])
        if tic in done or (only and tic not in only):
            continue
        m = meta.get(tic, {})
        try:
            with vp.time_limit(900):
                if cand["candidate_class"] == "periodic":
                    r = vet_periodic(cand, m)
                else:
                    r = vet_single(cand, m, clusters.get(tic, (-1, 1)))
        except Exception as e:
            r = dict(tic_id=tic, candidate_class=cand["candidate_class"],
                     disposition="VETTING-ERROR",
                     reason=f"{type(e).__name__}: {e}"[:200])
        base = dict(tic_id=tic, ra_deg=cand["ra_deg"], dec_deg=cand["dec_deg"],
                    period_d=cand["period_d"], depth_ppm=cand["depth_ppm"],
                    duration_h=cand["duration_h"], snr=cand["snr"],
                    n_transits=cand["n_transits"], t_event_btjd=cand["t_event_btjd"],
                    tmag=cand["tmag"], author=cand["author"], sector=cand["sector"],
                    contratio=m.get("contratio"), star_rad_rsun=m.get("star_rad_rsun"))
        base.update(r)
        row_df = pd.DataFrame([base]).reindex(columns=ALL_COLS)
        row_df.to_csv(VET_PATH, mode="a",
                      header=not os.path.exists(VET_PATH), index=False)
        print(f"[vet] TIC {tic} {cand['candidate_class']}: {r['disposition']} "
              f"- {str(r.get('reason', ''))[:110]}", flush=True)
    print("[vet] done")


if __name__ == "__main__":
    main()
