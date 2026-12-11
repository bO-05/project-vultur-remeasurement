# Project VULTUR

**Hunting for the transiting planets TESS already photographed but nobody catalogued** — especially single transits, long periods, and signals blended with neighbouring stars.

A solo project by Gilang Adam (Jakarta), run with AI agents on a small self-funded cloud fleet. Everything claimed here can be checked from the files in this repository or directly in NASA's public TESS archive.

![Scan progress](assets/scan_progress.png)

1,879,371 stars (Tmag ≤ 13, brightest first) — the scan covers everything; catalog cross-matching happens at the candidate stage, and its results are published per candidate. As of 11 Dec 2026: **1,879,371 processed, 751,095 raw flags, 200 of 200 shards complete — the scan is done**. Raw flags are not candidates — most are eclipsing binaries and systematics, which is what the vetting below is for.

## Final result: zero standing candidates

The full funnel, with every kill kept in the ledger:

| Stage | Count |
|---|---:|
| Bright stars scanned | 1,879,371 |
| Raw flags | 751,095 |
| Survivors carried through catalogue-layer vetting | 79 |
| Published 1 Dec 2026 as uncatalogued candidates | 24 |
| **Standing after all vetting through 11 Dec 2026** | **0** |

Kill accounting for the 24: 3 killed by independent follow-up, 2 blended eclipsing binaries found in the second-event search, 7 in the IJspeert et al. 2024 eclipsing-binary candidate catalogue (4 on-target binaries, 3 neighbour blends, including former flagship TIC 465453262), 11 failed stacked wide-grid centroiding (7 neighbour dips, 4 inconclusive), and the last survivor, TIC 447447071, is a grazing eclipsing binary. Its two dips sit 31.0006 cycles apart at the Gaia DR4 spectroscopic orbital period of 33.69651 days, its implied radius is above the planet ceiling at every period alias, and its TRICERATOPS false-positive probability at that period is 0.9999.

Two root causes, both now permanent pipeline layers. First, the original centroid screen used a single-sector 5×5-pixel window, which hid neighbours 25–80 arcsec away; its "centroid-clean" verdicts are void, and stacked wide-grid centroiding replaced it. Second, two catalogue layers were applied late: IJspeert et al. 2024 and Gaia NSS spectroscopic orbits. Both now run before any candidate is named.

The 79-survivor ledger, with measurements and every catalogue flag, is the record of the null result. No candidate from this scan is claimed.

## Does the pipeline actually work?

**Blind known-planet recovery: 12/12.** The sample was never catalogue-filtered, and the pipeline re-detected all 12 confirmed planets present in it, periods matching the archive to within 0.12%. That recovery rate and the zero standing candidates are both part of the result: the detector finds real transits, and the vetting layers above are what separate planets from binaries and neighbour light.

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

Run injection–recovery at scale, so the null result carries a measured sensitivity: the sizes and periods of planets this scan would have found, and the rate at which binaries and neighbour blends pass each vetting layer. Costed at **$2,500** from the project's real burn rate; compute or model credits cover the same items.

## Not claimed

No candidate from this scan is a confirmed, validated, or standing planet candidate. Nothing has been submitted to ExoFOP, because nothing survived to submit.

Contact: giladam01@gmail.com
