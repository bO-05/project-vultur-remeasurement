# Progress, methods summary, and budget

## Methods in one page

- **Sample:** all TESS stars with Tmag ≤ 13 (1,879,371), brightest-first, excluding TICs in the NASA Exoplanet Archive TOI list or confirmed-planet list at sample construction.
- **Detection** (`code/vultur_pipeline.py`): per star, one sector of SPOC 2-minute data where available, else QLP FFI light curves. Savitzky–Golay detrending at two windows; astropy Box Least Squares (periods 0.6 d to baseline/2, durations 0.04–0.33 d) with red-noise (CDPP-like) SNR; if no periodic flag, a matched-filter single-transit search (box widths 1.5–8 h). Thresholds: periodic SNR ≥ 9, SDE ≥ 7, ≥ 3 transits, duty cycle ≤ 0.25; single-transit SNR ≥ 11; depth window 400–40,000 ppm.
- **Photometric vetting** (`code/vetting_bright.py`, `vetting_bright_r2.py`): odd/even depth consistency, secondary-eclipse search, blend/contamination screens from TIC metadata, implied-radius cut for the credible core.
- **Centroid vetting** (`code/centroid_bright.py`, `code/centroid_bright_r2.py`): difference-image centroid vs target position on TESSCut/SPOC pixel data; dispositions CENTROID-CLEAN / -INCONCLUSIVE / -OFFSET with offsets in pixels, arcsec, and sigma.
- **Scale-up:** the bright-sample scan runs on 8 cloud boxes in shards of 9,397 stars, with hourly checkpointing; every shard's rows, errors, and flags are tallied and cross-checked by script at each checkpoint.

## Progress log (condensed)

| Date (2026) | Milestone |
|---|---|
| 19 Nov | Prototype: 8/8 known-planet control; 91 uncatalogued flags in partial sample |
| 23 Nov | Vetting round 1 complete: 732 TICs → 215 photometric survivors, core of 40 |
| 25 Nov | Vetting round 2 complete: 2,887 TICs → 705 survivors, core of 142 |
| 26 Nov | Centroid vetting of both cores complete: **57 centroid-clean** (21 + 36) |
| 27 Nov | Singles vetting complete: 3,048 → 39 survivors (20 planet-plausible); multisector second-transit search on the 20 |
| 28 Nov | Independent re-measurement (13/2/3) + centroid vetting of second events (0 clean / 10 inconclusive / 3 offset), published openly |
| 1 Dec | Full-sample scan at 61.37% (1,153,432 / 1,879,371), still running |

## Budget — what $2,500 buys (estimates, at the observed ~$32/day fleet burn)

| Item | Estimate |
|---|---:|
| Finish the scan (725,939 rows remaining; ~5–9 fleet-days depending on pace/MAST conditions) | $250 |
| Photometric + centroid vetting of the new flags from the remaining 39% (fleet time + reruns) | $400 |
| Injection–recovery at scale (hundreds of injections across period × depth × magnitude bins; fleet time) + larger known-object recovery run | $600 |
| Multisector / re-measurement follow-up of surviving candidates, SPOC 2-min cross-checks | $350 |
| Model credits for agent-run vetting, re-measurement, and reporting sessions | $600 |
| Reserve for follow-up sectors / reruns after vetting surprises | $300 |
| **Total** | **$2,500** |

All figures are estimates from the project's actual observed costs (fleet $1.3248/hour), not quotes. Compute credits or model credits in place of cash cover the same line items. Deliverables for the funded phase: completed sample scan, full vetting + centroid disposition of all flags, a published completeness curve from the injection run, an updated candidate table, and a public final report — including if the result is a calibrated null.
