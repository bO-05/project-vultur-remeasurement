<!-- Preserved verbatim: this was this repository's original README (28 Nov 2026, centroid update 29 Nov 2026), moved here when the README became the project evidence pack. Its data files are in ../data/ and also remain at the repository root. -->

# Project VULTUR — independent re-measurement of 18 claimed second transits

**Author:** Gilang Adam (Jakarta) — Project VULTUR, a solo search for uncatalogued exoplanet candidates in NASA's public TESS archive. **Date of this run:** 28 November 2026. **Data:** public TESS light curves (MAST / QLP and SPOC products). Anyone can re-extract every number below from the public archive.

## Why this exists

A box-filter multi-sector search over stars with a single known transit-like event produced 18 claimed *second* events. That search method had a ~100% false-alarm rate at these depths in prototype testing, so none of the 18 was believed. Each claimed event was therefore re-measured by a different method:

- **Flux product:** SAP flux (the original search used pipeline-default products)
- **Detrending:** 1.0-day rolling-median filter with the event masked out (original: Savitzky–Golay flattening)
- **Estimator:** local in-vs-out median depth on a centre/duration grid, plus a fixed-centre, fixed-duration estimator (original: global box scan)
- **Significance:** red-noise sigma from same-width boxes placed across the whole sector (original: box-scan MAD)

Verdict thresholds were fixed *before* the run:

- **CONFIRMED** — fitted depth ≥ 0.5× claimed, red-noise SNR ≥ 5, fixed depth ≥ 0.5× claimed
- **REJECTED** — fitted depth < 0.3× claimed and consistent with zero at red-noise level
- **INCONCLUSIVE** — anything in between, or the event sits near a data gap/edge

The run was executed offline from locally cached light curves, because MAST was unreachable from the author's network that morning.

## Result: 13 CONFIRMED · 2 REJECTED · 3 INCONCLUSIVE

Full per-target measurements: `remeasure_singles_progress.csv` (18 rows).

Two examples:

| TIC | Claimed 2nd event | Re-measured | Verdict |
|---|---|---|---|
| 447447071 | 5,674 ppm, SNR 15.6 | **−569 ppm** (fixed SNR −0.6) | REJECTED — the dip is not there |
| 469212332 | 1,098 ppm, SNR 10.2 | **1,220 ppm**, SNR 8.1 | CONFIRMED — the dip persists |

TIC 447447071 was the author's favourite candidate (smaller implied planet, stronger claimed signal). It did not survive.

TIC 469212332: first event BTJD 2288.75 (sector 36), second event BTJD 3058.51 (sector 64) — 769.8 days apart, each ~4 hours.

![TIC 469212332 — the same star dimming twice](../data/tic469212332_two_dips.png)

## What CONFIRMED does not mean

CONFIRMED means only that a dip persists under re-measurement with a different flux product, detrending, and estimator, on the **same** light curve. It is a robustness check, not an independent detection. It does **not** mean the dip is on the target star, and it does **not** mean any of the 13 is a planet.

Next step for all 13: centroid vetting (is each dip on-target, or is a neighbouring star faking it?). After that, survivors would be reported via ExoFOP. Zero of the 13 are claimed as planets.

## Centroid vetting of the 13 confirmed second events — 28 November 2026

Full per-target verdicts: `centroid_singles_tally.md` (13 rows).

Result: **0 CLEAN · 10 INCONCLUSIVE · 3 OFFSET.** The three offsets are dead as two-transit candidates — their second dip is on a neighbouring star, not the target: TIC 469212332 (0.71 px, 7.5 sigma), TIC 464300749 (0.61 px, 4.1 sigma), TIC 120281155 (0.50 px, 69.4 sigma). The 10 inconclusive events are undecided, not dead. There is no on-target two-transit survivor in this set.

The plot above of TIC 469212332's two dips is kept as the record of the re-measurement; its second dip belongs to the star next door.

For context, the same pipeline gave 21 centroid-clean survivors in round 1 and 36 in round 2 — 57 in total, a separate set from these 13.

## Files

- `remeasure_singles_progress.csv` — the full 18-row re-measurement log
- `centroid_singles_tally.md` — centroid vetting of the 13 confirmed second events (0 clean · 10 inconclusive · 3 offset)
- `tic469212332_two_dips.png` — the two events of TIC 469212332, plotted from the cached public data (SAP flux, rolling-median detrend)
