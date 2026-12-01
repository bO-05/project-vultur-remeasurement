# Validation — what the pipeline has and has not proven

## 1. Known-planet control (8/8)

Method: run the unchanged detection pipeline on 8 stars with known TESS planets (TOIs 2119.01, 1259.01, 3693.01, 1811.01, 2107.01, 6101.01, 1516.01, 1130.01) and compare the recovered period with the catalog period.

Result (`data/control_known_planets.csv`): **8/8 re-detected; period errors 0.014–0.082%.**

Honest caveats:
- The pass criterion is period recovery. Recovered **depths** run systematically below catalog depths for several targets (e.g. TOI 2119.01: 50,063 ppm catalog vs ~1,407 ppm measured). This is consistent with product/aperture differences between the catalog values and the light curves used here, but it has not been fully characterised — so depths in this project are treated as approximate, and implied planet radii are labelled "implied" everywhere.
- 8 controls is a sanity check, not a completeness measurement. A larger known-object recovery run across period/depth bins is part of the proposed funded work.

## 2. Injection–recovery pilot (n = 6, recalibrated)

Synthetic transits injected into real light curves, then run through detection + vetting (`data/injection_pilot_recal.csv`, original run in `data/injection_pilot_original.csv`):

| Case | Injected | Outcome |
|---|---|---|
| Hot sub-Neptune | P 2.3 d, 6,000 ppm | Recovered as periodic, SURVIVOR-PC |
| Warm Neptune | P 5.1 d, 2,500 ppm | Recovered as periodic, but **falsely rejected** by vetting (secondary-eclipse screen) |
| Deep hot Jupiter | P 9.7 d, 12,000 ppm | Found as single event at wrong epoch (offset 1.21 d) |
| Shallow super-Earth | P 3.8 d, 900 ppm | Found as single event at wrong epoch (offset 1.73 d) |
| Long-period, 2 transits | P 13.5 d, 4,000 ppm | **Missed** |
| Single transit | 3,000 ppm, 6 h | Recovered as single transit, SURVIVOR-PC |

Read plainly: the detector finds injected signals, epoch/period assignment for few-transit cases is unreliable, vetting can false-reject a real planet, and sensitivity at long periods is unproven. **There is no completeness curve yet.** Producing one — hundreds of injections across period × depth × magnitude bins, with recovery and false-positive rates reported per bin — is a defined, costed part of the funding proposal in `PROGRESS_AND_BUDGET.md`.

## 3. Independent re-measurement (fresh-method check)

The multisector second-transit claims were re-measured with a different flux product (SAP), different detrending (1-day rolling median, event masked), and a different estimator than the search that produced them, with verdict thresholds fixed before the run: 13 CONFIRMED (dip persists), 2 REJECTED, 3 INCONCLUSIVE. Centroid vetting of the 13 then found 0 cleanly on-target, 10 inconclusive, 3 offset onto neighbouring stars. Full data: `data/remeasure_singles_progress.csv`, `data/centroid_singles_tally.md`.

Lesson recorded, not hidden: the box-filter second-transit method had a ~100% false-alarm rate at these depths in prototype testing, and its 18-for-20 "upgrades" were treated as the method's signature, not as candidates, until the independent checks above dispositioned them.

## 4. Blind recovery at scale (found 1 Dec 2026, after the novelty check)

The vetting shortlists were never catalog-filtered (root cause in `NOVELTY_CHECK.md`), so the full chain — scan, photometric vetting, centroid vetting — unknowingly processed known objects and dispositioned them blind. Outcome for the 17 catalogued stars among the 57 centroid-clean survivors:

- **12/12 confirmed planets** in the set were passed as clean survivors — an inadvertent end-to-end recovery test an order of magnitude larger than the deliberate control, with periods recovered to 0.002–0.071%.
- **3 known TOI candidates** also passed (consistent — they are still candidates).
- **2 known false positives passed too** (TOI 1101.01, TOI 1993.01). Vetting is not perfect, and this is the cleanest measurement of that imperfection we have.

Blind recovery does not rescue the novelty of those 17 — they are known, and the candidate table now says so. What it does is validate the chain on real survey data rather than on a hand-picked control list.
