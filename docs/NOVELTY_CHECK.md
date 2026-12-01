# Novelty check — are these signals already known?

*Cross-match run 1 December 2026 against the live NASA Exoplanet Archive (TAP service): the `toi` table (TESS Objects of Interest, with TFOPWG dispositions) and `pscomppars` (confirmed planets). Every match below was also period-checked: all 17 periodic matches agree with our measured periods to within 0.12%, so they are the same signals, not different planets in the same systems.*

## The honest headline

Of the 57 centroid-clean periodic survivors:

| Status (1 Dec 2026) | Count |
|---|---:|
| **Not in the archive — uncatalogued** | **40** |
| Confirmed planets (already known) | 12 |
| TOI planet candidates (PC) | 2 |
| TOI active planet candidate (APC) | 1 |
| TOI false positives (FP) | 2 |

Of the 39 single-transit survivors: 36 not in the archive; 2 are confirmed planets (TOI-4406 b, TOI-3362 b) and 1 is TOI 1985.01 (APC) — TIC 469212332, already discussed in `REMEASUREMENT.md`.

## How the known ones got in (root cause, found by this check)

The fleet scan sample (all stars with Tmag ≤ 13) was never catalog-filtered — by design it scans everything, and a merge step tags rows as catalogued. But the script that cut the vetting shortlists (`build_merged_all.py`) never applied that tag, so known planets flowed into vetting. Vetting then did its job correctly — they *are* real transits, on-target — and they survived. The missing step was the catalog cross-match at shortlist time. It is now applied to every published table (see the `catalog_status_2026_12_01` column in `data/centroid_clean_candidates.csv`), and the shortlist builder is being fixed before the next vetting round.

## The 17 catalogued periodic survivors

| TIC | Status | Name / TOI | Period match |
|---|---|---|---|
| 230982885 | Confirmed planet | WASP-97 b (TOI 195.01) | 0.003% |
| 267263253 | Confirmed planet | HD 2685 b (TOI 135.01) | 0.019% |
| 149603524 | Confirmed planet | WASP-62 b (TOI 102.01) | 0.003% |
| 38846515 | Confirmed planet | WASP-100 b (TOI 106.01) | 0.030% |
| 25155310 | Confirmed planet | WASP-126 b (TOI 114.01) | 0.002% |
| 371443216 | Confirmed planet | MASCARA-4 b (TOI 1924.01) | 0.009% |
| 394657039 | Confirmed planet | TOI-159 b | 0.071% |
| 261867566 | Confirmed planet | TOI-905 b | 0.005% |
| 394561119 | Confirmed planet | TOI-1107 b | 0.012% |
| 394722182 | Confirmed planet | TOI-2236 b | 0.029% |
| 306648160 | Confirmed planet | TOI-3321 b | 0.013% |
| 453668803 | Confirmed planet | TOI-6564 b | 0.002% |
| 198077394 | TOI candidate (PC) | TOI 322.01 | 0.116% |
| 356590734 | TOI candidate (PC) | TOI 1951.01 | 0.023% |
| 235037761 | TOI candidate (APC) | TOI 131.01 | 0.043% |
| 271581073 | TOI false positive | TOI 1101.01 | 0.036% |
| 453464017 | TOI false positive | TOI 1993.01 | 0.015% |

## Eclipsing-binary catalog cross-match (same day)

The 57 were also checked against the two TESS eclipsing-binary catalogs on VizieR — Prša et al. 2022 (4,584 EBs, sectors 1–26, short cadence) and Kostov et al. 2025 (7,936 EBs): **zero of the 57 appear in either.** That does not prove none of them is an EB — both catalogs cover limited sectors/cadences, and our own vetting already classed most flags as likely EBs on light-curve shape — but none of the survivors is a *catalogued* EB. (One caution from this check itself: the IJspeert et al. 2024 OBAF table on VizieR is a search-*sample* table, not a detection list — membership in it says nothing about a star, and it was not used.)

## What this means, both ways

- **Against us:** any claim that all 57 are new is false, and earlier versions of this pack's tables (published hours earlier, same day) did not yet carry the catalog status. The 2 known false positives also passed our vetting — a real measure of its limits.
- **For the pipeline:** the full chain — scan, photometric vetting, centroid vetting — *blindly* re-detected 12 confirmed planets and held them as clean survivors, with no catalog knowledge. That is an inadvertent end-to-end recovery test far larger than our deliberate 8-planet control, and it cuts both ways exactly as a control should.
- **The remaining claim, precisely:** 40 periodic and 36 single-transit survivors have no entry in the NASA Exoplanet Archive as of 1 Dec 2026. Absence from the archive is not proof nobody has ever flagged them anywhere (community TOIs, survey candidate lists and the literature are not exhaustively indexed there); it is the strongest catalog check available, it is dated, and it will be re-run before any submission anywhere.
