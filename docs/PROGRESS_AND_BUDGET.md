# Progress, methods, architecture, and current run rate

*This document covers the setup as it actually runs today, with prices and rates as observed. The forward funding proposal (what a grant would buy next) is a separate document shared with the funding outreach — this repo records the present, not the pitch.*

## Methods in one page

- **Sample:** all TESS stars with Tmag ≤ 13 (1,879,371), brightest-first, in 200 shards of 9,397 stars. The scan deliberately covers everything; catalog cross-matching happens at the candidate stage and its results are published per candidate (`docs/NOVELTY_CHECK.md`).
- **Detection** (`code/vultur_pipeline.py`): per star, one sector of SPOC 2-minute data where available, else QLP FFI light curves. Savitzky–Golay detrending at two windows; astropy Box Least Squares (periods 0.6 d to baseline/2, durations 0.04–0.33 d) with red-noise (CDPP-like) SNR; if no periodic flag, a matched-filter single-transit search (box widths 1.5–8 h). Thresholds: periodic SNR ≥ 9, SDE ≥ 7, ≥ 3 transits, duty cycle ≤ 0.25; single-transit SNR ≥ 11; depth window 400–40,000 ppm.
- **Photometric vetting** (`code/vetting_bright.py`, `code/vetting_bright_r2.py`): odd/even depth consistency, secondary-eclipse search, blend/contamination screens from TIC metadata, implied-radius cut for the credible core.
- **Centroid vetting** (`code/centroid_bright.py`, `code/centroid_bright_r2.py`): difference-image centroid vs target position on TESSCut/SPOC pixel data; dispositions CENTROID-CLEAN / -INCONCLUSIVE / -OFFSET with offsets in pixels, arcsec, and sigma.
- **Independent re-measurement** (`code/remeasure_singles.py`): different flux product, detrending and estimator than the search, verdict thresholds fixed in advance.

## Architecture

| Stage | Where it runs | What happens |
|---|---|---|
| Sample build | Local | TIC query → 1,879,371 stars, brightest-first, split into 200 shards of 9,397 |
| Scan | 8 × Daytona cloud sandboxes (see run rate) | Each box takes one shard; 5–6 worker processes per box download light curves from MAST and run detection; per-star rows (scanned / error / flag) append to the shard CSV |
| Checkpointing | Agent-orchestrated, hourly | Five snapshots per checkpoint; rows, errors and flags tallied and cross-checked by script; worker counts adjusted if a box's memory peak approaches its limit; finished shards rotate to the next queued shard |
| Merge + shortlists | Local | Shard CSVs merge into one candidate file; shortlists cut by class, SNR and depth (the catalogued-flag bug found 1 Dec 2026 lived here — see the changes log) |
| Vetting | Local + spot sandbox time | Photometric vetting on merged light curves; centroid vetting on TESSCut pixel cutouts; re-measurement on SAP flux |
| Publication | This repo | Candidate tables, validation data, and methods notes pushed as results are verified |

Data inputs are all public and free: TESS light curves and pixel data from MAST, catalog cross-matches from the NASA Exoplanet Archive and VizieR. No telescope time, no proprietary data, no per-star data cost — the only metered inputs are cloud compute and AI tooling.

## Current run rate (factual, checked 1 Dec 2026)

**Unit prices** — Daytona published rates (daytona.io/pricing; unchanged since the fleet was configured on 21 Nov 2026):

| Resource | Published price |
|---|---:|
| Compute | $0.0504 per vCPU-hour |
| Memory | $0.0162 per GiB-hour |
| Storage | $0.000108 per GiB-hour (first 5 GiB free) |

**Fleet configuration** — 8 sandboxes, snapshot `daytona-medium` (2 vCPU / 4 GiB RAM / 8 GiB disk):

| Item | Calculation | Cost |
|---|---|---:|
| Per sandbox | 2 × $0.0504 + 4 × $0.0162 (+ ~$0.0003 storage) | **$0.1656 / hour** |
| Fleet (8 boxes) | 8 × $0.1656 | **$1.3248 / hour** |
| Fleet per day | $1.3248 × 24 | **≈ $31.80 / day** |

Workers per box (5–6) do not change the price — billing is on reserved resources, not CPU use.

**Observed throughput** — from the hourly checkpoint logs (checkpoints 225–226, 1 Dec 2026, and the preceding days): fleet pace ranges **~72–132 stars/minute** depending on MAST latency and shard mix; the scan is download-latency-bound, not compute-bound. That makes the effective scan cost **≈ $0.17–0.31 per 1,000 stars**.

**Spend so far (verified 1 Dec 2026, Daytona dashboard)** — the fleet runs on prepaid Daytona credit of $1,096.78 (19 Nov 2026). Balance read directly from the dashboard Wallet page on 1 Dec 2026: **$806.09 remaining, $290.69 consumed**. The Spending page (last 30 days) totals $294.35 across 132 sandboxes, and its breakdown matches the published unit prices exactly — 3,519.9 CPU-hours × $0.0504 = $177.40; 7,054.5 GiB-hours × $0.0162 = $114.28; disk $1.73; GPU $0.94 — so the billed reality and the published price list agree to the cent. December's spend at the time of reading: $14.58, consistent with ~half a day at the fleet burn rate. Account standing as shown on the dashboard: organisation "Personal", Tier 1, no payment card on file; GPU usage in the period was 6.3 minutes ($0.94) from a one-off capability test, not fleet work. Remaining balance ÷ fleet burn ≈ 25 days of runway. (The Spending page's 30-day total, $294.35, differs from the balance-derived consumption, $290.69, by $3.66 — the two dashboard pages' own figures over slightly different windows; both are quoted as displayed.)

**AI tooling (current, self-funded)** — the pipeline is built and run by AI agents under Gilang Adam's direction. The agent platforms in use are subscription products, not metered credits: Muse (primary agent; published plans: Power $20/month, Maximum $100/month), Claude (cross-check sessions; Pro $20/month, Max $100/month), ChatGPT/Codex (Plus $20/month) and Google AI/Gemini (Pro $19.99/month). These are currently paid out of pocket and are *not* covered by the Daytona credit above — which is why any forward budget lists them as their own line.

## Progress log (condensed)

| Date (2026) | Milestone |
|---|---|
| 19 Nov | Prototype: 8/8 known-planet control; 91 uncatalogued flags in partial sample |
| 23 Nov | Vetting round 1 complete: 732 TICs → 215 photometric survivors, core of 40 |
| 25 Nov | Vetting round 2 complete: 2,887 TICs → 705 survivors, core of 142 |
| 26 Nov | Centroid vetting of both cores complete: **57 centroid-clean** (21 + 36) |
| 27 Nov | Singles vetting complete: 3,048 → 39 survivors (20 planet-plausible); multisector second-transit search on the 20 |
| 28 Nov | Independent re-measurement (13/2/3) + centroid vetting of second events (0 clean / 10 inconclusive / 3 offset), published openly |
| 1 Dec | Full-sample scan at 61.6% (1,157,663 / 1,879,371), still running; archive + EB-catalog cross-match published (`docs/NOVELTY_CHECK.md`) |

## Funding note

A detailed, line-by-line funding proposal for the completion phase (finishing the scan, vetting the remaining flags, injection–recovery at scale, and the AI-tooling subscriptions above) is maintained separately and shared with the project's grant outreach, so that this repository stays a record of the work and its actual costs rather than a pitch. The run rate above is the factual basis every figure in that proposal is built from.

## Thresholds, fixes and changes log

The care discipline this project works to: thresholds are set before a measurement run, and changes or bug fixes after the fact are documented rather than silently absorbed.

- **Detection/vetting thresholds** are constants in the published code (`code/`), unchanged between the deliberate control run and the survey scan.
- **Re-measurement verdict thresholds** (what counts as CONFIRMED / REJECTED / INCONCLUSIVE) were fixed before the run and published with the original note (`docs/REMEASUREMENT.md`).
- **Injection pilot recalibration:** the first injection run's epoch scoring was mis-calibrated; results were re-scored and both versions are published (`data/injection_pilot_original.csv`, `data/injection_pilot_recal.csv`) rather than replacing the original quietly.
- **Centroid filing bug:** an early centroid run mis-filed results between rounds; caught, fixed, and both rounds re-run — the tallies in this pack are from the corrected runs.
- **Catalog cross-match gap (found 1 Dec 2026):** the vetting shortlist builder never applied the merge step's catalogued flag, so known planets entered vetting. Found by a fresh archive cross-match, root-caused in `docs/NOVELTY_CHECK.md`, catalog status now published per-candidate, and the builder is being fixed before the next vetting round.
