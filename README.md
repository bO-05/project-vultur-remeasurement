# Project VULTUR

**Hunting for the transiting planets TESS already photographed but nobody catalogued** — especially single transits, long periods, and signals blended with neighbouring stars.

A solo project by Gilang Adam (Jakarta), run with AI agents on a small self-funded cloud fleet. Everything claimed here can be checked from the files in this repository or directly in NASA's public TESS archive. **Candidates, not discoveries.**

![Scan progress](assets/scan_progress.png)

1,879,371 stars (Tmag ≤ 13, brightest first) — the scan covers everything; catalog cross-matching happens at the candidate stage, and its results are published per candidate. As of 4 Dec 2026: **1,401,329 processed, 563,162 raw flags, 149 of 200 shards complete**, on 8 boxes at ~$32/day. Raw flags are not candidates — most are eclipsing binaries and systematics, which is what the vetting below is for.

## The candidates

![The 57 centroid-clean survivors, cross-matched](assets/candidates_scatter.png)

Two vetting rounds over the scanned portion, then centroid vetting to check each dip is actually on the target star:

| | Round 1 | Round 2 |
|---|---:|---:|
| Vetted | 732 | 2,887 |
| Passed photometric vetting | 215 | 705 |
| Credible core (Rp ≤ 2 Rjup, ≥ 4 transits) | 40 | 142 |
| **Centroid-clean** | **21** | **36** |

Then the step that matters most — a fresh cross-match against the NASA Exoplanet Archive (1 Dec 2026, `docs/NOVELTY_CHECK.md`). Of the 57 survivors: **40 are not in the archive**, 12 are confirmed planets the pipeline re-detected *blind* (the shortlists were never catalog-filtered — root cause documented in the novelty check), 3 are known TOI candidates, and 2 are known false positives that our vetting wrongly passed.

The full table — TIC, coordinates, period, depth, SNR, implied radius, centroid offset, and catalog status — is in `data/centroid_clean_candidates.csv`. Strongest five *uncatalogued*:

| TIC | Period (d) | Depth (ppm) | SNR | Implied Rp (Rjup) |
|---|---:|---:|---:|---:|
| 357911163 | 2.39 | 12,448 | 118.3 | 1.32 |
| 320913313 | 2.73 | 3,498 | 112.8 | 1.58 |
| 394340319 | 3.04 | 6,746 | 111.8 | 1.53 |
| 256162644 | 2.71 | 14,947 | 106.7 | 1.49 |
| 305839017 | 3.01 | 13,504 | 90.2 | 1.39 |

## Does the pipeline actually work?

**Known-planet control: 8/8.** Run unchanged on 8 known TESS planets, it re-detected all 8 and recovered their periods to within 0.014–0.082% (`data/control_known_planets.csv`).

**Injection–recovery: a pilot, honestly labelled.** Six injected signals: 2 recovered as periodic, 2 as singles at wrong epochs, 1 as a single transit, 1 missed — and vetting falsely rejected one real one. That is a smoke test, not a completeness curve. Producing the real curve is funded work, not a claim (`docs/VALIDATION.md`).

## The result we publish even though it hurts

Single-transit survivors were chased across sectors for second transits, then re-measured with a completely different method (thresholds fixed in advance): 13 dips real, 2 rejected, 3 inconclusive. Centroid vetting then showed **none of the 13 second events cleanly on-target** — 10 inconclusive, 3 on neighbouring stars, including the favourite candidate below, whose "second transit" belongs to the star next door.

![TIC 469212332 — two dips, the second one not on this star](data/tic469212332_two_dips.png)

Full write-up, preserved as originally published: `docs/REMEASUREMENT.md`.

## Code and data

- `code/` — the actual pipeline: detection, photometric vetting (both rounds), centroid vetting, injection testing, independent re-measurement. Public data only; no accounts or keys needed to reproduce.
- `data/` — candidate table, control results, injection pilot, re-measurement log and tally, the plot above.
- `docs/VALIDATION.md` — what the pipeline has and has not proven, caveats included.
- `docs/PROGRESS_AND_BUDGET.md` — methods, milestone log, and costs.

## What support would do

Finish the remaining 478,042 stars, vet their flags the same way, and run injection–recovery at scale — so the end result, candidates or a calibrated null, can be trusted. Costed at **$2,500** from the project's real burn rate; compute or model credits cover the same items.

## Not claimed

No candidate here is a confirmed or validated planet. No statistical validation has been run on the 57 yet, and nothing has been submitted to ExoFOP — that follows the remaining checks.

Contact: giladam01@gmail.com
