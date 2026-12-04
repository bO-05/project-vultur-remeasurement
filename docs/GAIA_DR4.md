# Gaia DR4 cross-match of the VULTUR survivors

**Date:** 2026-12-04 · **Query:** ESA Gaia TAP (`gea.esac.esa.int/tap-server/tap`),
tables `gaiadr4.gaia_source`, `gaiadr4.ap_xp`, `gaiadr4.nss_two_body_orbit`,
`gaiadr4.vari_classifier_result`, `gaiadr4.gaia_exoplanet_candidates` ·
**Script:** `gaia_dr4_xmatch.py` (in `~/workspace/vultur/`, fixed 2026-12-04 — see below) ·
**Data:** [`data/gaia_dr4_crossmatch.csv`](data/gaia_dr4_crossmatch.csv)

## Targets

79 targets: the 40 uncatalogued periodic survivors (centroid-clean, NOT IN ARCHIVE
per the 2026-12-01 NASA Exoplanet Archive check) plus the 39 singles survivors.
Nearest Gaia source within 10 arcsec of each TIC position.

## Headline numbers

| | count / 79 |
|---|---|
| Matched to a Gaia DR4 source | **79** (median separation 0.32″, max 4.09″) |
| With GSP-Phot radius (`radius_gspphot`) | **78** (also Teff + mass for the same 78) |
| RUWE > 1.4 (binary / astrometric-excess suspects) | **8** |
| With an NSS two-body orbit solution | **35** |
| Gaia variability classifier = ECL (eclipsing binary) | **18** |
| ECL **and** NSS two-body orbit | **12** |
| In `gaia_exoplanet_candidates` | **0** |

## RUWE > 1.4 — binary suspects

| TIC | RUWE | kind |
|---|---|---|
| 304071827 | 11.69 | periodic |
| 456609929 | 8.18 | periodic |
| 235013992 | 3.98 | single |
| 363933313 | 3.03 | periodic |
| 375879953 | 2.46 | single |
| 407584737 | 2.25 | periodic |
| 374860590 | 1.89 | periodic |
| 266851670 | 1.42 | single |

28 of 79 have no RUWE at all (masked in DR4 — 2-parameter solutions); a missing
RUWE is **not** a clean bill of health. One target, TIC 344800831, has a
negative parallax (S/N −0.5) — its distance is unconstrained.

## Variability classifier = ECL (18)

TICs, with classifier probability: 364537633 (0.998), 301247295 (0.997),
384742846 (0.997), 256162644 (0.997), 411685204 (0.991), 360961597 (0.990),
122418298 (0.988), 424996219 (0.985), 237332597 (0.978), 357911163 (0.976),
394585218 (0.972), 456609929 (0.952), 89329656 (0.927), 305839017 (0.926),
371839073 (0.911), 451483379 (0.676), 403019014 (0.665), 221682205 (0.210).
15 periodic, 3 singles. Other classes: SOLARLIKE 5, LPV 3, SPB 1, CP 1.

**Read this carefully:** an ECL label is a suspect flag, not a kill. Gaia's
classifier was trained on variable stars, and a deep planetary transit can look
eclipsing-binary-like to it. The 12 ECL targets that *also* have an NSS
two-body orbit solution are the stronger binary cases — 122418298, 237332597,
256162644, 301247295, 305839017, 357911163, 360961597, 371839073, 384742846,
394585218, 424996219, 451483379. The 6 ECL-only targets need an independent
check (odd/even depth, secondary eclipse, centroid) before any disposition.

## NSS two-body orbit solutions (35)

119385625, 120281155, 122418298, 142148228, 150300654, 201251813, 237332597,
256162644, 273026743, 278683641, 282090844, 291436895, 301247295, 305839017,
307717272, 308991822, 329538966, 341229321, 341731802, 343142458, 343757299,
349909808, 356448225, 357911163, 360961597, 371839073, 384742846, 394340319,
394585218, 410314066, 424996219, 426569140, 447447071, 451483379, 469212332.
(49 NSS rows across these 35 sources — some have two solutions.) An NSS orbit
does not by itself kill a transit candidate — the NSS period must be compared
against the TESS period before concluding the transit is the binary — but any
survivor on this list needs that comparison in vetting round 3.

## Hero and reserve

- **TIC 356584675 (hero): clean.** RUWE 0.95, no NSS solution, no variability
  class, R = 1.775 R☉, Teff = 6272 K, log g = 4.01. Nothing in DR4 argues
  against it. Proceeds to the Dec 4 kill-gate as planned.
- **TIC 394340319 (reserve): flagged.** NSS two-body orbit, P = 461.5 d,
  e = 0.19 (verified by direct re-query), and RUWE masked. The NSS period must
  be checked against its TESS period; until then it stays reserve, not hero.
- **TIC 320913313 (already killed):** RUWE masked, R = 2.82 R☉, Teff = 6282 K,
  no NSS, no vari class. DR4 adds nothing to its story.

## What did not survive the check

Nothing was removed by this pass alone — DR4 flags are inputs to vetting
round 3, not dispositions. No survivor appears in Gaia's own exoplanet
candidate table, so DR4 neither confirms nor independently recovers any of
the 79 as planets.

## Query notes (two bugs found and fixed on 2026-12-04)

1. The first run failed on both services. ESA returned "Cannot parse query …
   Unknown table vultur_targets": ADQL requires uploaded tables to be
   referenced as `TAP_UPLOAD.<name>`. Fixed in the script; ESA then answered
   all five queries. The AIP mirror still returns an opaque error even with
   the fix, so ESA is the working route and AIP remains fallback-only.
2. The first successful CSV undercounted variability classes (25 instead of
   28). DR4 `vari_classifier_result` carries one row per classifier
   (`Ovr`, `OvrCv`, `Multiclass`) per source, and the `Multiclass` row has a
   masked best class; the script's dict-overwrite kept whichever row the
   server returned last. Fixed to keep, per source, the highest-probability
   non-masked row. ECL count was 18 in both versions; the LPV 3 were the ones
   previously hidden. Counts above are from the fixed re-run, independently
   re-checked with direct count queries (NSS: 49 rows / 35 distinct sources;
   vari: 68 rows / 49 distinct sources).
