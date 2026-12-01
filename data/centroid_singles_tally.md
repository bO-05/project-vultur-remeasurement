# VULTUR — centroid vetting of the 13 confirmed second transits

**Author:** Gilang Adam (Jakarta) — Project VULTUR, a solo search for uncatalogued
exoplanet candidates in NASA's public TESS archive.
**Date of this run:** 28 November 2026.
**Data:** public TESS pixel data (MAST / SPOC TPF and TESSCut products).
**Script:** `centroid_singles_second.py` (same centroid pipeline as rounds 1+2).
**Source file:** `results/bright/centroid_results_singles_second.csv` (13 rows).

## Why this exists

The re-measurement pass (see README.md) confirmed 13 of 18 claimed second
events are real dips. A real dip is not a planet claim: the dip still has to
be on the target star, not on a neighbouring star in the same pixels.
Centroid vetting answers that question by comparing the centroid of the
difference image (in-transit minus out-of-transit) with the target position.

## Result: 0 CLEAN · 10 INCONCLUSIVE · 3 OFFSET

| TIC | Disposition | Offset | Significance | Note |
|---|---|---|---|---|
| 469212332 | OFFSET | 0.71 px (15 arcsec) | 7.5σ | Second dip is on a neighbouring source |
| 464300749 | OFFSET | 0.61 px (13 arcsec) | 4.1σ | Second dip is on a neighbouring source |
| 120281155 | OFFSET | 0.50 px (11 arcsec) | 69.4σ | Second dip is on a neighbouring source |
| 410314066 | INCONCLUSIVE | — | — | Difference image too weak (peak −7.8σ) |
| 264766922 | INCONCLUSIVE | — | — | Only 2 in-transit frames in pixel data |
| 356448225 | INCONCLUSIVE | — | — | Difference image too weak (peak 1.0σ) |
| 259117607 | INCONCLUSIVE | — | — | Difference image too weak (peak −13.6σ) |
| 451134562 | INCONCLUSIVE | 0.34 px | 54.9σ | Offset neither clean nor offset — no verdict |
| 206541859 | INCONCLUSIVE | 0.46 px | 3.4σ | Offset neither clean nor offset — no verdict |
| 341295670 | INCONCLUSIVE | — | — | Difference image too weak (peak −2.5σ) |
| 235013992 | INCONCLUSIVE | — | — | Difference image too weak (peak −36.4σ) |
| 230981701 | INCONCLUSIVE | — | — | Difference image too weak (peak −19.2σ) |
| 404194387 | INCONCLUSIVE | — | — | Difference image too weak (peak −34.9σ) |

## What this means

There is **no on-target two-transit survivor in this set**. TIC 469212332 —
the strongest story in the earlier draft of this work, two dips 769.8 days
apart — is dead as a two-transit candidate: its first dip is real, its
second dip belongs to a neighbour. The 10 inconclusive events are undecided,
not dead; they need better pixel data or a manual look before anything can
be said either way.

For context, the same pipeline on the periodic (multi-transit) candidates
gave 21 centroid-clean survivors in round 1 and 36 in round 2 — 57 in
total. Those are a separate set from these 13 single-transit second events,
and they are candidates, not discoveries. Zero of the 13 here are claimed
as planets.
