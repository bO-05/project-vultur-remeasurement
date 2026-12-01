# Project VULTUR — a solo, AI-agent search for missed transiting planets in NASA's TESS archive

**Author:** Gilang Adam (Jakarta, Indonesia) — independent AI product engineer.
**Contact:** giladam01@gmail.com · Portfolio: https://asynchronope.tech · GitHub: https://github.com/bO-05
**Status of this document:** evidence pack, 1 December 2026. Everything below is checkable from the files in this repository or from the public TESS archive (MAST). Nothing here is claimed as a discovery.

## What VULTUR is

A search of NASA's public TESS light curves for transiting candidates that earlier searches were likely to miss — especially **single transits, long periods, and signals blended with neighbouring stars**. The sample is pre-filtered against the NASA Exoplanet Archive TOI list and confirmed-planet list, so every flag is, by construction, uncatalogued at scan time (and re-checked per candidate).

The work is run by one person with AI agents (built with Muse), on a small self-funded cloud fleet. The point of this pack is that a reader can verify that in minutes — scale, method, validation, candidates, and failures included.

## Scale — verified progress (checkpoint 225, 1 Dec 2026, ~17:47 WIB)

| | |
|---|---|
| Sample | 1,879,371 stars, Tmag ≤ 13, brightest-first, in shards of 9,397 |
| Processed | **1,153,432 rows (61.37%)** |
| Raw flags (unvetted) | 459,941 |
| Shards complete | 117 of 200 |
| Fleet | 8 cloud boxes, ~$1.32/hour total (~$32/day), download-latency-bound |
| Remaining | 725,939 rows |

Raw flags are **not** candidates. Most will be eclipsing binaries and systematics; that is what the vetting below is for.

## Validation before discovery claims

**Known-planet control — 8/8.** Before trusting the pipeline on unknown stars, it was run on 8 known TESS planets. It re-detected all 8, recovering catalog periods to within **0.014–0.082%**. Full table: `data/control_known_planets.csv`; honest caveats (including that recovered depths run systematically below catalog depths for several targets) in `docs/VALIDATION.md`.

**Injection–recovery — pilot only, and we say so.** A 6-case recalibrated pilot recovered 2 injections as periodic, 2 as single events at offset epochs, and 1 as a single transit; 1 long-period 2-transit case was missed, and 1 recovered periodic was falsely rejected by vetting as an eclipsing binary. That is a smoke test, **not** a completeness curve. Doing this properly, at scale, is one of the specific things outside funding would pay for (`docs/VALIDATION.md`, `data/injection_pilot_recal.csv`).

## Vetting results so far

Periodic candidates (two rounds over the scanned portion):

| | Round 1 | Round 2 |
|---|---|---|
| TICs vetted | 732 | 2,887 |
| Passed photometric vetting (SURVIVOR-PC) | 215 | 705 |
| Likely eclipsing binaries | 488 | 2,056 |
| Blend-suspects | 29 | 126 |
| Credible core (Rp ≤ 2 Rjup, ≥ 4 transits) | 40 | 142 |
| **Centroid-clean (dip on target star)** | **21** | **36** |

**The 57 centroid-clean survivors are listed in full** — TIC, coordinates, period, depth, SNR, transits, implied radius, centroid offset — in `data/centroid_clean_candidates.csv`. They are **candidates, not discoveries**: they still need follow-up (additional sectors, SPOC 2-minute cross-checks, and ultimately ExoFOP reporting, which has not been done yet).

Single-transit candidates: 3,048 vetted → 39 photometric survivors, 20 planet-plausible. A multisector search for second transits, an **independent re-measurement** (different flux product, detrending, and estimator; thresholds fixed before the run), and centroid vetting of those second events are written up in the re-measurement note (`data/remeasure_singles_progress.csv`, `data/centroid_singles_tally.md`). Headline of that sub-result, stated plainly: 13 dips confirmed real, 2 rejected, 3 inconclusive — and centroid vetting then showed **0 of the 13 second events cleanly on-target** (10 inconclusive, 3 on neighbouring stars, including the author's favourite candidate). We publish that because a search that only publishes its wins cannot be trusted on its wins. The original stand-alone write-up of that experiment is preserved verbatim at `docs/REMEASUREMENT.md`.

## Code

`code/` contains the actual pipeline used: detection (`vultur_pipeline.py`), photometric vetting (`vetting_bright.py`, `vetting_bright_r2.py`), centroid vetting (`centroid_bright.py`, `centroid_bright_r2.py`), injection testing (`inject_test.py`), and the independent re-measurement (`remeasure_singles.py`). All data inputs are public (MAST / NASA Exoplanet Archive); no accounts or keys are required to reproduce the methods.

## What outside support would fund

See `docs/PROGRESS_AND_BUDGET.md`. In short: finish the remaining 39% of the sample, vet its flags the same way, and run injection–recovery at a scale that produces a real completeness curve — so the final result, candidates or null, is calibrated. Estimated total: **$2,500**, mostly cloud compute at ~$32/day plus model credits for the agent-run vetting. Compute or model credits in place of cash work equally well.

## What VULTUR is not

- No candidate here is a confirmed or validated planet.
- No statistical validation (e.g. vespa/FPP) has been run on the 57.
- Nothing has been submitted to ExoFOP yet (that step requires the author's own account and will follow the remaining checks).
