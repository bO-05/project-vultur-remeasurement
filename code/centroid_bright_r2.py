#!/usr/bin/env python3
"""
Project VULTUR - Stage 3 centroid vetting, BRIGHT sample, ROUND 2.
Adapted 2026-11-26 from centroid_bright.py: writes ONLY to
results/bright/centroid_results_r2.csv (round-1 file untouched) and defaults
to merged_candidates_all.csv, which holds all 142 round-2 core TICs
(the round-1 default merged_candidates_completed.csv holds 0 of them).
Adapted 2026-11-23: reads results/bright/merged_candidates_completed.csv and writes
ONLY to results/bright/centroid_results_r2.csv. Never touches the prototype
results/centroid_results.csv.

For each target: fetch the discovery sector's pixel data (SPOC TPF if the
star was a 2-min target, else a TESSCut FFI cutout), build the difference
image D = mean(out-of-transit frames) - mean(in-transit frames), and
measure the flux-weighted centroid of D. If the dip is on the target star,
the D centroid coincides with the out-of-transit light centroid; a
significant offset means the dip belongs to a neighbouring star (blend /
background EB). Centroid uncertainty from frame-bootstrap (30 draws).

Dispositions: CENTROID-CLEAN (offset < 0.5 px and < 3 sigma),
CENTROID-OFFSET (offset >= 0.5 px at >= 3 sigma), CENTROID-INCONCLUSIVE
(anything else, incl. no pixel data or a weak difference image).

Checkpointed to results/bright/centroid_results_r2.csv.
"""
import os, sys, warnings
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("XDG_CACHE_HOME", os.path.join(BASE, "cache"))
os.environ.setdefault("ASTROPY_CACHE_DIR", os.path.join(BASE, "cache", "astropy"))
sys.path.insert(0, BASE)
warnings.filterwarnings("ignore")

import vultur_pipeline as vp

RES = os.path.join(BASE, "results")
OUT = os.path.join(RES, "bright", "centroid_results_r2.csv")
PIXEL_ARCSEC = 21.0


def get_tpf(tic, ra, dec, sector):
    """SPOC TPF for the sector, else TESSCut cutout. Returns (tpf, source)."""
    import lightkurve as lk
    from astropy.coordinates import SkyCoord
    try:
        with vp.time_limit(240):
            res = lk.search_targetpixelfile(f"TIC {tic}", mission="TESS",
                                            author="SPOC", sector=int(sector))
            if len(res):
                return res[0].download(), "SPOC TPF"
    except Exception:
        pass
    with vp.time_limit(300):
        res = lk.search_tesscut(SkyCoord(ra, dec, unit="deg"), sector=int(sector))
        if len(res) == 0:
            raise RuntimeError("no TESSCut cutout")
        return res[0].download(cutout_size=11), "TESSCut"


def centroid(img):
    """Flux-weighted centroid (x, y) of a non-negative image."""
    w = np.clip(img, 0, None)
    tot = w.sum()
    if tot <= 0:
        return np.nan, np.nan
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    return float((w * xx).sum() / tot), float((w * yy).sum() / tot)


def analyse(tpf, in_mask, out_mask, ra, dec):
    """Difference-image centroiding in a 5x5 window centred on the WCS
    target pixel (v2: the v1 aperture-blob mask could latch onto a bright
    neighbour and the full-stamp noise reference was poisoned by edge
    sources; the control planet TOI 1259.01 validates this geometry -
    its difference peak lands on the WCS target pixel)."""
    from astropy.coordinates import SkyCoord
    flux = np.asarray(tpf.flux.value if hasattr(tpf.flux, "value") else tpf.flux)
    flux = np.where(np.isfinite(flux), flux, 0.0)
    out_img_full = np.mean(flux[out_mask], axis=0)
    try:
        tx, ty = tpf.wcs.world_to_pixel(SkyCoord(ra, dec, unit="deg"))
        tx, ty = float(tx), float(ty)
    except Exception:
        j = np.unravel_index(np.argmax(out_img_full), out_img_full.shape)
        ty, tx = float(j[0]), float(j[1])
    H, W = out_img_full.shape
    x0 = int(min(max(round(tx) - 2, 0), W - 5)); y0 = int(min(max(round(ty) - 2, 0), H - 5))
    win = (slice(y0, y0 + 5), slice(x0, x0 + 5))
    out_img = out_img_full[win]
    in_img = np.mean(flux[in_mask], axis=0)[win]
    D = out_img - in_img
    cx, cy = centroid(D)
    ox, oy = centroid(out_img)
    # bootstrap: centroid scatter AND difference-peak noise
    rng = np.random.default_rng(42)
    in_idx = np.where(in_mask)[0]; out_idx = np.where(out_mask)[0]
    cents, peaks = [], []
    for _ in range(30):
        bi = rng.choice(in_idx, size=len(in_idx), replace=True)
        bo = rng.choice(out_idx, size=min(len(out_idx), 400), replace=True)
        Db = np.mean(flux[bo], axis=0)[win] - np.mean(flux[bi], axis=0)[win]
        bx, by = centroid(Db)
        if pd.notna(bx):
            cents.append((bx, by))
        peaks.append(float(np.max(Db)))
    cents = np.array(cents); peaks = np.array(peaks)
    sig = float(np.sqrt(np.var(cents[:, 0]) + np.var(cents[:, 1]))) if len(cents) >= 10 else np.nan
    peak_sig = float(np.std(peaks)) if len(peaks) >= 10 else np.nan
    d_snr = float(np.max(D) / peak_sig) if (pd.notna(peak_sig) and peak_sig > 0) else np.nan
    off = float(np.hypot(cx - ox, cy - oy)) if pd.notna(cx) else np.nan
    return dict(aperture_px=25, diff_peak_snr=d_snr,
                centroid_x=cx, centroid_y=cy, out_centroid_x=ox, out_centroid_y=oy,
                offset_px=off, offset_arcsec=off * PIXEL_ARCSEC if pd.notna(off) else np.nan,
                offset_sigma=(off / sig) if (pd.notna(off) and pd.notna(sig) and sig > 0) else np.nan,
                centroid_boot_sigma_px=sig,
                n_in_frames=int(in_mask.sum()), n_out_frames=int(out_mask.sum()))


def process(cand, tic):
    row = dict(tic_id=int(tic), candidate_class=cand["candidate_class"],
               sector=str(cand["sector"]), pixel_source="", disposition="",
               offset_px=np.nan, offset_arcsec=np.nan, offset_sigma=np.nan,
               diff_peak_snr=np.nan, aperture_px=np.nan, n_in_frames=0,
               note="")
    with vp.time_limit(900):
        tpf, src = get_tpf(tic, float(cand["ra_deg"]), float(cand["dec_deg"]),
                           cand["sector"])
        row["pixel_source"] = src
        t = np.asarray(tpf.time.value)
        dur_d = float(cand["duration_h"]) / 24.0
        if cand["candidate_class"] == "periodic":
            P = float(cand["period_d"]); t0 = float(cand["t_event_btjd"])
            ph = ((t - t0) / P) % 1.0
            dph = np.minimum(ph, 1.0 - ph) * P  # days from transit centre
            in_mask = dph < dur_d / 2.0
            out_mask = (dph > 2.0 * dur_d) & (dph < P / 2.0 - dur_d)
        else:
            tev = float(cand["t_event_btjd"])
            in_mask = np.abs(t - tev) < dur_d / 2.0
            out_mask = (np.abs(t - tev) > 2.0 * dur_d) & (np.abs(t - tev) < 3.0)
        finite = np.isfinite(t)
        in_mask &= finite; out_mask &= finite
        if in_mask.sum() < 3:
            row.update(disposition="CENTROID-INCONCLUSIVE",
                       note=f"only {int(in_mask.sum())} in-transit frames in pixel data")
            return row
        res = analyse(tpf, in_mask, out_mask,
                      float(cand["ra_deg"]), float(cand["dec_deg"]))
        row.update(res)
        off, sig, dsnr = res["offset_px"], res["offset_sigma"], res["diff_peak_snr"]
        if pd.isna(dsnr) or dsnr < 3:
            row.update(disposition="CENTROID-INCONCLUSIVE",
                       note=f"difference image too weak (peak {dsnr:.1f} sigma)")
        elif pd.notna(off) and off < 0.5 and pd.notna(sig) and sig < 3:
            row.update(disposition="CENTROID-CLEAN",
                       note=f"dip centroid on target: offset {off:.2f}px ({sig:.1f} sigma)")
        elif pd.notna(off) and off >= 0.5 and pd.notna(sig) and sig >= 3:
            row.update(disposition="CENTROID-OFFSET",
                       note=f"dip centroid offset {off:.2f}px = {off * PIXEL_ARCSEC:.0f} arcsec "
                            f"({sig:.1f} sigma) - dip is on a neighbouring source")
        else:
            row.update(disposition="CENTROID-INCONCLUSIVE",
                       note=f"offset {off:.2f}px at {sig:.1f} sigma - neither clean nor offset")
    return row


def main():
    targets = [int(x) for x in sys.argv[1:]]
    cands_file = os.environ.get("VULTUR_CANDS", os.path.join(RES, "bright", "merged_candidates_all.csv"))
    cands = pd.read_csv(cands_file).set_index("tic_id")
    done = set()
    if os.path.exists(OUT):
        done = set(int(x) for x in pd.read_csv(OUT)["tic_id"])
    for tic in targets:
        if tic in done:
            continue
        try:
            row = process(cands.loc[tic], tic)
            is_error = False
        except Exception as e:
            # Fetch failure (e.g. MAST proxy 403) is NOT a disposition: record
            # it separately so the star stays un-done and a relaunch retries
            # it. Writing it into centroid_results.csv as CENTROID-INCONCLUSIVE
            # poisoned run 2 (2026-11-23): all 31 remaining stars were marked
            # done by ProxyErrors while MAST was blocked.
            row = dict(tic_id=tic, candidate_class="", sector="",
                       pixel_source="", disposition="CENTROID-INCONCLUSIVE",
                       note=f"ERROR {type(e).__name__}: {e}"[:180])
            is_error = True
        if is_error:
            err_path = OUT.replace("centroid_results_r2.csv",
                                   "centroid_errors_r2.csv")
            pd.DataFrame([row]).to_csv(
                err_path, mode="a",
                header=not os.path.exists(err_path), index=False)
        else:
            pd.DataFrame([row]).to_csv(OUT, mode="a", header=not os.path.exists(OUT),
                                       index=False)
        print(f"[centroid] TIC {tic}: {row['disposition']} "
              f"off={row.get('offset_px')} src={row.get('pixel_source')} "
              f"{str(row.get('note', ''))[:80]}", flush=True)
    print("[centroid] done")


if __name__ == "__main__":
    main()
