# Project VULTUR — independent re-measurement of 18 claimed second transits

**Author:** Gilang Adam (Jakarta) — Project VULTUR, a solo search for uncatalogued
exoplanet candidates in NASA's public TESS archive.
**Date of this run:** 28 November 2026.
**Data:** public TESS light curves (MAST / QLP and SPOC products). Anyone can
re-extract every number below from the public archive.

## Why this exists

A box-filter multi-sector search over stars with a single known transit-like
event produced 18 claimed *second* events. That search method had a ~100%
false-alarm rate at these depths in prototype testing, so none of the 18 was
believed. Each claimed event was therefore re-measured by a different method:

- **Flux product:** SAP flux (the original search used pipeline-default products)
- **Detrending:** 1.0-day rolling-median filter with the event masked out
  (original: Savitzky–Golay flattening)
- **Estimator:** local in-vs-out median depth on a centre/duration grid, plus a
  fixed-centre, fixed-duration estimator (original: global box scan)
- **Significance:** red-noise sigma from same-width boxes placed across the
  whole sector (original: box-scan MAD)

Verdict thresholds were fixed *before* the run:

- **CONFIRMED** — fitted depth ≥ 0.5× claimed, red-noise SNR ≥ 5, fixed depth ≥ 0.5× claimed
- **REJECTED** — fitted depth < 0.3× claimed and consistent with zero at red-noise level
- **INCONCLUSIVE** — anything in between, or the event sits near a data gap/edge

The run was executed offline from locally cached light curves, because MAST
was unreachable from the author's network that morning.

## Result: 13 CONFIRMED · 2 REJECTED · 3 INCONCLUSIVE

Full per-target measurements: [`remeasure_singles_progress.csv`](remeasure_singles_progress.csv) (18 rows).

Two examples:

| TIC | Claimed 2nd event | Re-measured | Verdict |
|---|---|---|---|
| 447447071 | 5,674 ppm, SNR 15.6 | **−569 ppm** (fixed SNR −0.6) | REJECTED — the dip is not there |
| 469212332 | 1,098 ppm, SNR 10.2 | **1,220 ppm**, SNR 8.1 | CONFIRMED — the dip persists |

TIC 447447071 was the author's favourite candidate (smaller implied planet,
stronger claimed signal). It did not survive.

TIC 469212332: first event BTJD 2288.75 (sector 36), second event BTJD 3058.51
(sector 64) — 769.8 days apart, each ~4 hours.

![TIC 469212332 — the same star dimming twice](tic469212332_two_dips.png)

## What CONFIRMED does not mean

CONFIRMED means only that a dip persists under re-measurement with a different
flux product, detrending, and estimator, on the **same** light curve. It is a
robustness check, not an independent detection. It does **not** mean the dip is
on the target star, and it does **not** mean any of the 13 is a planet.

Next step for all 13: centroid vetting (is each dip on-target, or is a
neighbouring star faking it?). After that, survivors would be reported via
ExoFOP. Zero of the 13 are claimed as planets.

## Files

- `remeasure_singles_progress.csv` — the full 18-row re-measurement log
- `tic469212332_two_dips.png` — the two events of TIC 469212332, plotted from
  the cached public data (SAP flux, rolling-median detrend)
