#!/usr/bin/env python3
"""
Project VULTUR - Stage 2 injection-recovery spot check.

Injects synthetic trapezoidal transits into REAL scanned light curves
(stars with no Stage 1 candidate), then runs the exact Stage 1 detection
chain (detrend -> BLS / single-transit search, scan thresholds) and the
Stage 2 vetting tests on anything recovered. Calibrates, honestly, what
the pipeline finds and what it misses.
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
import vetting

RES = os.path.join(BASE, "results")
THR = dict(snr_periodic=9.0, sde_min=7.0, snr_single=11.0,
           depth_min=400.0, depth_max=40000.0)

CASES = [
    dict(name="hot_subNeptune", period=2.30, depth_ppm=6000, dur_h=2.5, single=False),
    dict(name="warm_Neptune", period=5.10, depth_ppm=2500, dur_h=3.0, single=False),
    dict(name="deep_hotJupiter", period=9.70, depth_ppm=12000, dur_h=4.0, single=False),
    dict(name="shallow_superEarth", period=3.80, depth_ppm=900, dur_h=2.0, single=False),
    dict(name="long_period_2transit", period=13.50, depth_ppm=4000, dur_h=5.0, single=False),
    dict(name="single_transit", period=None, depth_ppm=3000, dur_h=6.0, single=True),
]


def inject(t, flux, t_start, period, depth_frac, dur_d, single):
    """Multiply flux by a trapezoidal transit model. Returns event epochs."""
    model = np.ones_like(t)
    half = dur_d / 2.0
    ramp = 0.2 * dur_d
    if single:
        epochs = [t_start]
    else:
        epochs = []
        e = t_start
        while e < t.max() - half:
            epochs.append(e)
            e += period
    for e in epochs:
        dt = np.abs(t - e)
        full = dt <= (half - ramp)
        edge = (dt > (half - ramp)) & (dt < half)
        model[full] -= depth_frac
        model[edge] -= depth_frac * (half - dt[edge]) / ramp
    return flux * model, epochs


def run_detection(lc):
    """Exact Stage 1 chain. Returns (kind, result_dict, arrays) or (None,...)."""
    best = None; best_arrays = None
    for wd in (0.35, 0.7):
        flat = vp.detrend(lc, wd)
        t = np.asarray(flat.time.value); y = np.asarray(flat.flux.value)
        dy = np.asarray(flat.flux_err.value)
        dy = np.where(np.isfinite(dy) & (dy > 0), dy, np.std(y))
        if len(t) < 200:
            continue
        r = vp.bls_search(t, y, dy, float(t.max() - t.min()))
        if r and (best is None or r["sde"] > best["sde"]):
            best = r; best_arrays = (t, y, dy)
    if best_arrays is None:
        return None, None, None
    t, y, dy = best_arrays
    res = best
    duty_ok = res["duration_h"] <= 0.25 * res["period"] * 24.0
    if duty_ok and res["snr"] >= THR["snr_periodic"] and res["sde"] >= THR["sde_min"] \
            and THR["depth_min"] <= res["depth_ppm"] <= THR["depth_max"] \
            and 0.5 <= res["duration_h"] <= 8.0 and res["n_transits"] >= 3:
        return "periodic", res, (t, y, dy)
    st = vp.single_transit_search(t, y, dy)
    if st and st.get("isolated") and st["snr"] >= THR["snr_single"] \
            and THR["depth_min"] <= st["depth_ppm"] <= THR["depth_max"] \
            and 1.0 <= st["duration_h"] <= 8.0:
        return "single_transit", st, (t, y, dy)
    return None, (res, st), (t, y, dy)


def main():
    prog = pd.read_csv(os.path.join(RES, "scan_progress.csv"))
    prog = prog.drop_duplicates(subset=["tic"], keep="last")
    cands = pd.read_csv(os.path.join(RES, "candidates.csv"))
    scanned = prog[(prog["status"] == "scanned") &
                    (~prog["tic"].isin(cands["tic_id"]))]
    # six hosts across different sectors
    hosts = []
    scanned = scanned.assign(sec_num=pd.to_numeric(scanned["sector"], errors="coerce"))
    for sec in (1, 3, 5, 8, 12, 34, 2, 6, 27, 61):
        sub = scanned[scanned["sec_num"] == sec]
        if len(sub):
            hosts.append(sub.iloc[0])
        if len(hosts) == 6:
            break
    rows = []
    for case, host in zip(CASES, hosts):
        tic = int(host["tic"])
        row = dict(case=case["name"], host_tic=tic, host_sector=str(int(host["sec_num"])),
                   host_author=host["author"], injected_period_d=case["period"],
                   injected_depth_ppm=case["depth_ppm"], injected_dur_h=case["dur_h"],
                   recovered="no", recovered_period_d=np.nan,
                   recovered_depth_ppm=np.nan, recovered_snr=np.nan,
                   vetting_disposition="", note="")
        try:
            with vp.time_limit(600):
                lc = vetting.load_sector_lc(tic, host["author"], int(host["sec_num"]))
                t = np.asarray(lc.time.value); f = np.asarray(lc.flux.value)
                t_start = t.min() + 1.3 + (0.37 * (case["period"] or 5.0))
                f2, epochs = inject(t, f, t_start, case["period"],
                                    case["depth_ppm"] / 1e6, case["dur_h"] / 24.0,
                                    case["single"])
                import lightkurve as lk
                lc2 = lk.LightCurve(time=lc.time, flux=f2 * lc.flux.unit,
                                    flux_err=lc.flux_err)
                kind, res, arrays = run_detection(lc2)
                row["n_injected_events"] = len(epochs)
                if kind == "periodic":
                    per_err = abs(res["period"] - case["period"]) / case["period"]
                    ok = per_err < 0.03 or abs(res["period"] * 2 - case["period"]) / case["period"] < 0.03 \
                        or abs(res["period"] / 2 - case["period"]) / case["period"] < 0.03
                    row.update(recovered="periodic" if ok else "periodic_wrong_period",
                               recovered_period_d=res["period"],
                               recovered_depth_ppm=res["depth_ppm"],
                               recovered_snr=res["snr"])
                    if ok:
                        tt, yy, _ = arrays
                        oe = vetting.odd_even_test(tt, yy, res["period"], res["t0"],
                                                   res["duration_h"] / 24.0)
                        sec = vetting.secondary_scan(tt, yy, res["period"], res["t0"],
                                                     res["duration_h"] / 24.0)
                        disp = "SURVIVOR-PC"
                        if pd.notna(oe["oe_diff_sigma"]) and oe["oe_diff_sigma"] >= 3.0 \
                                and pd.notna(oe["oe_rel_diff"]) and oe["oe_rel_diff"] >= 0.15:
                            disp = "LIKELY EB (odd/even) - FALSE REJECTION"
                        elif pd.notna(sec["secscan_sigma"]) and sec["secscan_sigma"] >= 4.0 \
                                and pd.notna(sec["secscan_depth_ppm"]) \
                                and sec["secscan_depth_ppm"] >= 0.08 * res["depth_ppm"]:
                            disp = "LIKELY EB (secondary) - FALSE REJECTION"
                        row["vetting_disposition"] = disp
                        row["note"] = (f"oe_diff_sigma={oe['oe_diff_sigma']:.2f} "
                                       f"sec_sigma={sec['secscan_sigma']:.2f}")
                elif kind == "single_transit":
                    dt_ev = min(abs(res["t_event"] - e) for e in epochs)
                    row.update(recovered="single_transit" if dt_ev <= 0.35 else "single_wrong_epoch",
                               recovered_depth_ppm=res["depth_ppm"],
                               recovered_snr=res["snr"],
                               vetting_disposition="SURVIVOR-PC" if dt_ev <= 0.35 else "",
                               note=f"event epoch offset {dt_ev:.2f} d")
                else:
                    bls_res, st_res = res if isinstance(res, tuple) else (None, None)
                    bits = []
                    if bls_res:
                        bits.append(f"best BLS snr={bls_res['snr']:.1f} sde={bls_res['sde']:.1f} "
                                    f"n_tr={bls_res['n_transits']} P={bls_res['period']:.2f}")
                    if st_res:
                        bits.append(f"single search snr={st_res['snr']:.1f} "
                                    f"depth={st_res['depth_ppm']:.0f}ppm "
                                    f"dur={st_res['duration_h']:.2f}h "
                                    f"isolated={st_res.get('isolated')}")
                    row["note"] = "; ".join(bits)
        except Exception as e:
            row["note"] = f"ERROR {type(e).__name__}: {e}"[:180]
        rows.append(row)
        print(f"[inject] {case['name']} on TIC {tic}: recovered={row['recovered']} "
              f"{row['vetting_disposition']} {row['note'][:100]}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES, "injection_results.csv"), index=False)
    print(df.to_string())


if __name__ == "__main__":
    main()
