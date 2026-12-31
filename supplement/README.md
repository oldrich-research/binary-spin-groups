# Supplement to "How the shares of three groups of binaries with different spin-orbit ratios change with eccentricity"
To recompute the numbers of the paper: enter this folder, run `python fetch_tables.py` (gets the tables of other owners, two minutes), then `sh all_numbers.sh` (Python 3, numpy, scipy; about three minutes).
It compares each output with the kept one; `NUMBERS.md` names commands and output locations for the analyses. Without `fetch_tables.py` everything still runs and says which numbers it skips.
`sh all_numbers.sh refit` also repeats the fits of the model, and the check with the binaries missing from the main sample. `python figure.py fig1.pdf` draws Fig. 1 (matplotlib).
Author: Oldřich Dvořák, research@oldrich.me. Made with Python 3.13.5, numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2.

**Tables S1 and S2** of the paper stand in this file: the decisions behind the paper with the time of each, and every check set beforehand with its limit and first outcome. The list of all recorded decisions and trials is `decisions.tsv`; the original texts, programs and checksum records of the checks are in `registration/`.

## Licences
Text, programs and results of the author: CC BY 4.0. Tables with rows of Gaia, listed in `LICENSE-GAIA.txt`: contains data of ESA's mission Gaia, processed by the DPAC, distributed under CC BY-NC 3.0 IGO; credit: ESA, Gaia DPAC. Not for commercial use without ESA's permission. Tables that `fetch_tables.py` gets stay under the terms of their owners.

`outputs/complete` holds what every program printed when the paper was made (with the fetched tables), `outputs/shipped` what it prints without them. `measure_spin.py` also needs astropy and TESS files.

## What is missing from the samples
The archive returns at most 50,000 rows for a query and does not say when it cuts an answer. One of the 16 queries for the orbits was cut there: 6,252 of 623,021 orbits did not reach us. We found this on 28 December 2026, after the analysis; the samples and all fits stay as they were.
- Of the 28,032 orbits with P_orb 6-20 d, an error of e below 0.05 and 5000-6900 K, 249 are missing. They lie further south (median declination -31 against +5 degrees) and do not differ detectably in P_orb, e, brightness, parallax, temperature and the relative frequencies of the three common orbit types from the 2,301 that the same query returned (smallest p 0.17): `cut_query.tsv`.
- 54 of the 249 pass all cuts of the main sample and have a period in the survey, 23 of them in the likelihood box: `missed_main.tsv`. Scored afterwards with the frozen fits, they give -0.2 +- 2.6 and +3.1 +- 2.6; all 2,090 together give +146.0 +- 20.3 and +144.0 +- 21.6, and +115.0 +- 20.0 over the constant-weight fit found later. This is an addition, not a second test. A new fit to the 2,090 (`20_added_checks.py refit`, output `added_refit.txt`) moves the three positions from 1.094, 1.641 and 2.239 to 1.094, 1.640 and 2.244 and changes the three relative shares in each bin of Table I by less than 0.018 each, less than their original errors. To repeat analyses that use only `stars.tsv` as their stellar input, append the rows of `missed_main.tsv` to a copy of `stars.tsv`; the columns are the same.
- The two target lists lack 27 and 19 binaries that pass their cuts and have no period in the survey; `main_parents.tsv` lacks 62 of 7,428.
- 790 further orbits of these types (623,811 in all) have no row in `gaia_source` and so no temperature or brightness there. The number of orbits with our cuts agrees exactly with the archive's own count.
- 2,315 orbits pass the cuts in P_orb, error of e and temperature but have no parallax in `gaia_source`, a known issue of the release, and are not in the sample: `no_parallax.tsv`.

- The query for the rotation periods from Gaia's own photometry had stopped after 3 of its 24 parts, and the first comparison rested on 307 stars. `gaia_photometric.tsv` is complete since 28 December; its first 307 rows are the old table.

`gaia_queries.py` now compares every part that it fetches with the archive's own count and stops if they differ.

## Table S1. Decisions and when they were taken
Printed here are the choices that touch a number, a verdict, the choice of a sample or a word such as "beforehand" in the paper, the weightiest first, and one row for each kind of study that was run and left out. `decisions.tsv` lists all recorded decisions and trials, one line each (215 lines), in order of time.

How to read it. Times are UTC, 2026; all dates are in December. **Seal**: the time in our checksum record. **Note**: a time written in one of our texts. **File**: only the time stamp of a file; it shows that the thing existed then, not when it was decided. These are our own records, not entries in a public registry. The checksum records and texts of the four sets of checks are in `registration/` (not the plan of the first search, row 1 of `decisions.tsv`); the names of other working files are given so that the source of a time is clear, and most of those files are not in this package.
Samples: first half, second half (of the main sample) · 58 = orbits not from Gaia · first set, second set = new stars. In `decisions.tsv` these are "search" or "look", "reserved", samples 3, 4 and 5; "both" are both halves; "through 4" is everything but the second set.
Models: **S** smooth curve · **L** three constant heights · **P** tidal friction: a response proportional to frequency times a factor with one peak; with the lowest stable spin unless another is named · **B** the model of the paper, branches with changing weights · **C** branches with constant weights. A pair of gains of B is over S and over C. "On : between" are counts in the ranges of the groups and between them. "Review 1" and "review 2" are second analyses with separately written programs that we had made on 27 December.

| | decision | when, and how we know | seen by then | what it did | paper |
|---|---|---|---|---|---|
| 1 | Form of the model B: tilted branches, weights changing smoothly with e | 27 Dec 02:41 and 02:54, note in PREREG3.md | both halves, 58, first set | All gains of B on these samples (+146 and +141 on the main sample, +40 and +44, +7.2 and +0.2, +7.4 and +11.0) come after the look. Only the second set tests B. The parameters of the 02:41 fit were not kept. | Abstract, II, III, Table III, VII |
| 2 | Replace P by B as the main model; leave P out of the alternatives for the second set; strike the sentence that P scores higher | 27 Dec 02:41 to 02:57:09, seal PREREG3; struck 03:58, note ADDENDUM-3 | at 02:57 both halves, 58, first set; at 03:58 everything | P with the highest stable spin and the centre of its peak set to 1/3 of the spin (8 numbers) scores +33.9 ± 11.1 above B (14 numbers) on the main sample, +28.6 ± 10.8 on finer grids without a new fit. On the first set +5.6 ± 4.6, second set −1.7 ± 2.7, the 58 +2.1 ± 1.5, Kepler +3.4 ± 2.6 (computed 28 Dec 23:59). With the centre left free (9 numbers) P gains 0.34 more on the main sample. | Abstract, III, V |
| 3 | Likelihood box 0.18 < e < 0.62, 0.85 < R < 3.4 instead of 0.18 ≤ e < 0.60, 0.7 < R < 3.5 | 27 Dec 01:18, file fit_main.py | both halves | 2,067 binaries enter the fits instead of 2,137. | II, IV |
| 4 | Cuts of the main sample, the comparison and the limits of the first checks | 27 Dec 00:41:24, seal PREDICTION | first half, about 200 numbers with TESS periods | 2,137 binaries in the descriptive box. Earlier programs allowed 5000-6700 K, e 0.12-0.70, R 0.6-4. | II, IV |
| 5 | Seek a new sample (first set) instead of loosening the rule for the 58 | 27 Dec 01:48:53, file fourth_pool.py; 01:50:38, seal PREREG2 | both halves, 58 | 2,400 candidates, less ten of the secondary list and ten within 4″ of our earlier list: 2,380. For 31 of the 354 ratios from the table of doi:10.5281/zenodo.25397634 had entered a comparison at 01:19, for 28 ratios with periods of Gaia at 01:06; together 56 stars. Light curves of 7 of the 354 were already on disk. | V |
| 6 | Add three checks of variants of P for the first set | 27 Dec 01:58:28 and 02:10:44, seal PREREG2 | both halves, 58; light curves of 58 and 139 of the 354 on disk, no period extracted | The position 1/3 was noticed in the fit to the main sample, then set as a check. See Table S2. | III, V |
| 7 | Choose the second set (error of e 0.05-0.08) and freeze B, S, C, rule, code and limits | 27 Dec 02:47:58, file fifth.npz; 02:57:09, seal PREREG3 | both halves, 58, first set; a look at the survey's periods for errors of 0.05-0.10 (922 binaries) | 2,046 less six within 4″ of our earlier list: 2,040. 607 files, with the light curves of 75 of the 251, were on disk; without these 75 the gains are +12.3 ± 5.2 and +6.1 ± 5.6. | V |
| 8 | Leave out SB9 systems with periods of the survey as a class | 27 Dec 01:32:54, seal PREREG | the counts of 27 Dec 00:45 | Seven systems, five in the box. With them the pair of B changes from +7.2, +0.2 to +7.2, −2.0. Two of the seven (3006, 1934) had not been in the counts. | V |
| 9 | Temperature limits for the 58 | 27 Dec 01:32:54, seal PREREG (programs) | both halves, counts of candidates | Text: 4900-7000 K or unknown. Programs: 5000-6900 K for published periods, 4900-7000 K or unknown for ours. 22 of the 58 have no temperature. | V |
| 10 | Keep the 58; do not restrict them to known temperatures | 27 Dec 01:48, file third_posthoc.txt | the result of the 58 | 36 with a temperature: L +7.8 ± 2.5, B +8.8 ± 2.1 and +5.2 ± 2.5. 22 without: L −3.5 ± 1.5, B −1.6 ± 1.4 and −5.1 ± 2.2. | V |
| 11 | Report scores normalised on the box | first checks: 27 Dec 01:14, file frozen.txt; 58: announced in PREREG, 01:32:54 | first checks: both halves; 58: counts and properties of the candidates, earlier eclipse and SB9 counts (one of the 58 was in the TESS eclipse count); when the result was first seen is not known to the minute | First checks +7.3 → +2.6, missed either way. 58: +5.3 → +4.3. All later scores are normalised. | IV, V |
| 12 | Rule that accepts a period of ours | 27 Dec 01:32:54, seal PREREG | periods of 147 stars of the main sample and the published ones | Tuned on these stars: 77 accepted, 71 within 15 % (92 %, median 1.009; PREREG.md says 90 %, 1.004). The same rule in all samples; up to six sectors for the 58, four later. | V |
| 13 | Program of the Kepler count: fitted e instead of eclipse phases, P1min, 0.6 < R < 4 | 27 Dec 00:45:41, seal extern.py | both halves | 97 → 91 systems, 42 : 6 either way. The first form of the program returned no star, because the class code is in lower case. Other choices of the same tables: 43 : 6, 42 : 5, 38 : 4. | V |
| 14 | TESS eclipses: limit kept, table read later | limit 27 Dec 00:41:24, seal; count 01:19, file extern2.txt | both halves, Kepler count | 18 : 5; without three stars of the main match 16 : 5; with a proxy ≥ 0.18 instead of 0.10 6 : 4. | V |
| 15 | Search again for better fits; reject trials with a box probability ≤ 10⁻⁹ | 27 Dec 10:35 to 11:10, files 19_later_search.py, later_fits.json | everything | The first better C had given +126.6 and +19.0 (second set); the best gives +115.5 and +16.0 instead of +140.9 and +15.8. The guard was set after spurious scores near 500,000. The first fits stay the reference. | Abstract, III |
| 16 | Ranges 0.365 and 0.492 and smoothing 0.04 for the three modes | 27 Dec 00:49, file jumps_both.txt; 04:44, note CHANGES-5 | both halves, first checks | Description only. The first checks used 0.03 and other ranges. | III |
| 17 | Orbits lost in a cut query: keep the sample, add the scores | cut 27 Dec 00:20, file pull_sb.log; found 28 Dec 19:26, file miss.py | everything | 6,252 of 623,021 orbits. With the 23 lost binaries of the box +146.0 and +144.0. | II, III |
| 18 | Complete the periods from Gaia's photometry | stopped 27 Dec 00:33, file pull_rotsb.log; completed 28 Dec 19:18 and 21:15, files | everything, and the null result from 307 stars | 307 stars, 47 : 50 → 2,550 stars, 354 : 362 → 2,581 with the lost orbits, 361 : 367. Agreement with TESS 25 of 136 → 219 of 1,142. | II, VII |
| 19 | Match within 4″ instead of the planned 2″ | 27 Dec 00:31, file tars_look.npz; plan in PLAN.md | Gaia periods and line widths of the first half | Two of 6,238 binaries lie beyond 2″ (e 0.03), none in a box. No earlier run at 2″ is recorded. | II |
| 20 | Tests of selection: ranges of P_orb, matched counts, weights, falling recovery | 27 Dec 03:58, note ADDENDUM-3 | everything | They replace the claim, now dropped, that detection cancels. Second set: odds ratio 1.0 for groups 3 and 2, +5.6 ± 7.2 for changing shares at equal recovery. | III, V |
| 21 | Shares inside the box instead of before the cut in R | 27 Dec 04:26, note CHANGES-3 | everything | 51 % in groups and 17 % floor became 54 % and 18 %. Check F3 keeps the shares before the cut. | III, Tables I, III |
| 22 | Errors in Table I printed as at least 0.01; shares of the last bin of the 58 left out | 27 Dec 10:35, file | everything | Four errors would print as 0.00. The bin had read 0/100/0 (34) from 14 systems. | Tables I, III |
| 23 | Agreement of TESS with Kepler periods given for all stars, not only for those that agree within 25 % | 27 Dec 04:26, note CHANGES-3 | everything | 16-25 d: median 0.95 instead of 0.98; ≥ 25 d: 10 of 397 agree. | II |
| 24 | Keep the rounded table for the fits | 27 Dec 04:26, note CHANGES-3 | everything | In full precision 2,068 binaries, +146.5 and +141.6, odds ratios 12.3 and 12.6 instead of 12.7 and 11.6. | II |
| 25 | Leave out orbits without a parallax in DR4 | with the cuts of row 4; tried 28 Dec 19:18, file | everything | With parallaxes of DR3 141 more would enter the box; alone they give +12.8 and +13.7. Not used. | II |
| 26 | Claims withdrawn: steps and capture, 9 to 12 standard errors against every smooth law, one friction ratio, a fourth group, a resonance at 1/3 of the spin, first sight of the groups | 27 Dec 01:14 to 04:26, notes and reviews 1, 2 | the results they rested on | None is in the paper. The first look had put the density ratio 9 to 12 standard errors above every smooth curve tried; a smooth distribution with several modes reaches it in 509 and 1,821 of 4,000 trials (with wider smoothing in 65 and 494, then 1 and 34). | I, IV, V, VI |

Studies run and left out, one row each; details in `decisions.tsv`.

| study | when | result |
|---|---|---|
| lag between the blue and the red light wave | 26 Dec 23:26 | −0.0016 ± 0.0018 rad, 2,883 stars |
| asymmetry of the light wave | 26 Dec 23:54 | +0.003 ± 0.015 |
| sense of revolution of the orbits over the sky; in neighbouring binaries | 26 Dec 23:59; 27 Dec 00:13 | 1.2 % pattern along the ecliptic, an effect of the scanning; −0.009 ± 0.013 |
| direction of time between segments of the light curve | 27 Dec 00:03 | symmetric but for an early drift |
| line widths of Gaia as a measure of spin | 27 Dec 00:15 | floor near 9 km/s in giants; not usable |
| line widths of APOGEE as a measure of spin | 27 Dec 01:19 | medians 1.11, 1.72, 2.26 of 270 stars with broad, overlapping ranges; no separate groups |
| periods from Kepler and K2 for Gaia orbits | 27 Dec 00:47, 01:06 | Kepler 7 : 1 of 19, K2 18 : 4 of 33; many weak signals at R = 1 |
| other stars: cooler than 5000 K, hotter than 6900 K, subgiants, orbits of 20-45 d, nearly circular orbits | 27 Dec 00:54 | groups in subgiants, not in hot stars nor beyond 20 d; first mode near 1.00 below 4900 K |
| cuts on amplitude, sectors, neighbours, survey flags, orbit type, sky, temperature, period | 27 Dec 00:49 | density ratio 1.6 to 6.0 against 2.45 without a cut; none adopted |
| shuffled spins or eccentricities | 27 Dec 00:49, 01:19 | 0.92 ± 0.06 against 2.45; within cells of period, temperature and e 2.07 ± 0.06 |
| test for a jump at each passage | 27 Dec 01:19 | +0.07 ± 0.09, +0.04 ± 0.11, +0.28 ± 0.16; no clear jump |
| fixed spacings of the groups; power laws and other forms of friction | 27 Dec 00:47 to 02:45 | none kept |
| simulated samples from the smooth curve | 27 Dec 01:50 | L loses to S in all 60 |
| other inputs for the 58, the Kepler systems and our own periods; other cuts on our periods | 27 Dec 03:45, 28 Dec 19:18 | no sign of a gain and no passed check changes, except B over C for the 58, which is near 0 |

## Table S2. Every check set beforehand, with its limit and first outcome
The limits were written in the texts of `registration/`. For A to F the text names the recorded program (`verdict.py`) as the one that decides; the ranges below are its ranges, ends included; `python registration/check.py` compares the files here with the checksum records. "First outcome" is the value of the program fixed with the check. The checks are not independent of each other.

**Second half of the main sample** (PREDICTION.md, seal 27 Dec 00:41:24; survey match 00:41:38, output 00:41:42; seen before: the first half)

| check | limit | first outcome | |
|---|---|---|---|
| A1, A2, A3: mode of R at e 0.20-0.32, 0.37-0.46, 0.49-0.57 | 1.05-1.13, 1.55-1.70, 2.18-2.36 | 1.085, 1.638, 2.228 | passed, passed, passed |
| B1, B2, B3: growth along groups 1, 2, 3 | 0.90-1.12, 0.90-1.12, 0.90-1.10 | 1.079, 1.049, 1.302 | passed, passed, **missed** |
| C1, C2: equal weights at e | 0.335-0.385, 0.455-0.510 | 0.370, 0.504 | passed, passed |
| D, the main check: binned mixture minus smooth curve | ≥ 10 (the text says > 10; upper end 10⁹) | +7.3 ± 14.6 (first half +39.1) | **missed** |
| E: one ratio of frictions for both passages | within 2.5 standard errors | 4.93 ± 0.44 and 6.76 ± 0.80, 2.0 standard errors | passed; not claimed |
| F: density at R 2.65-3.05 over the mean of the densities at 2.30-2.65 and 3.05-3.51, e 0.58-0.70 | 1.0001 to 99 | 2.0 times, 61 binaries | passed; not claimed |
| Rule for giving up the case | D negative, or more than two of the eleven missed | D positive, two missed | did not apply |
| G, Kepler eclipses | density ratio > 1.3 | 8.2 (42 : 6) | passed |
| G, TESS eclipses | density ratio > 1.3 | 4.2 (18 : 5) | passed |
| G2, SB9 orbits with periods of the survey, not in the first half | density ratio > 1.3 | 1.56 (4 : 3 of 16) | above the limit but imprecise; no minimum number had been set |

**Orbits not from Gaia** (PREREG.md, seal 27 Dec 01:32:54; output 01:45; seen before: both halves, eclipse and SB9 counts)

| check | limit | first outcome | |
|---|---|---|---|
| T1: L over S, not normalised | ≥ +5 with at least 60 systems; below 0 fails | +5.3 ± 3.2 with 58; normalised +4.3 ± 3.2 | undecided |
| T2: P over S | > 0 | +6.9 ± 3.3; normalised +5.8 ± 3.3 | met |
| T3: density ratio | ≥ 1.3 | 1.65 (24 : 17); with exact widths 1.66 | met |
| Secondary list, 27 Gaia orbits with periods from other surveys: L over S | > 0 | +5.2 ± 1.9 (20 in the box); normalised +4.9 ± 1.9 | met; not blind |
| ASAS-SN orbits | reported apart, do not count | L over S +1.1 ± 0.7 (7) | no limit |
| Expected | 22 published and 60 to 200 own periods; T1 +8 ± 4 for 80 systems | 18 and 40 | fewer than expected |

**First set of new stars** (PREREG2.md, seals 27 Dec 01:50:38, 01:58:28, 02:10:44; seen before: both halves, the 58, and ratios of 31 stars from another table). At least 150 detections; 354.

| check | limit | first outcome | |
|---|---|---|---|
| T1: L over S | ≥ +8; below 0 fails | +37.6 ± 8.8 | passed |
| T2: P over S | ≥ +8; below 0 fails | +44.5 ± 8.6 | passed |
| T3: density ratio | ≥ 1.3 | 3.41 (186 : 64) | passed |
| Which is better, P or L | P − L > +5 for P, < −5 for L, else open | +6.9 ± 7.4 | for P by the rule, within one standard error |
| First addendum: P with the highest instead of the lowest stable spin | > 0 | +6.8 ± 4.3 (no output of that day found; computed 28 Dec from the parameters fixed then) | met |
| T4, second addendum: P with the centre of its peak at 1/3 of the spin over L (both refitted to the main sample) | > 0 | +7.6 ± 6.4 (full precision +7.7) | met |
| T5: position of that centre, all else kept | within 2 errors of 1/3, error < 0.04; beyond 3 errors fails | 0.318 ± 0.008, 1.8 errors | met; precision withdrawn later (row 2 of Table S1) |

**Second set of new stars** (PREREG3.md, seal 27 Dec 02:57:09; output 03:20:58; seen before: everything above). At least 120 detections in the box; 251.

| check | limit | first outcome | |
|---|---|---|---|
| F1: B over S | ≥ +4; below 0 fails | +23.2 ± 6.1 | passed |
| F2: B over C | ≥ +4; below 0 fails | +15.8 ± 6.4 | passed |
| F3: decline of the share of group 1 from e 0.18-0.30 to 0.42-0.62 | > 2 standard errors | 0.77 ± 0.10, 7.5 standard errors | passed |
| To be reported in any case | shares in three ranges of e; P_orb below and above 13 d | Table III; group 3 does not lead at e 0.42-0.62 | no limit |

## Tables (tab separated, one header line)
| file | content |
|---|---|
| `stars.tsv` | main sample, 6,238 binaries with velocity orbits of Gaia DR4 and rotation periods of the TESS All-Sky Rotation Survey, rounded as they were when the model was fitted: Gaia DR4 identifier, orbital period, eccentricity and its error, rotation period, ratio R, temperature, absolute magnitude, half (`look`: used to set the checks of Table II; `aside`: opened afterwards) |
| `stars_full_precision.tsv` | the same in full precision, with a mark for binaries that are also in doi:10.5281/zenodo.25397634. In full precision one more star, at the lower limit of e, falls into the likelihood box: 2,068 stars, gains +146.5 and +141.6, odds ratios 12.3 and 12.6 |
| `main_parents.tsv` | all Gaia orbits that we received with the cuts of the main sample, e 0.10-0.62 and a parallax above 2.05 mas, with or without a period in the rotation survey |
| `fourth_targets.tsv`, `fifth_targets.tsv` | first and second set of new stars: the 2,380 and 2,040 binaries for which a period was sought, in full precision, so that the rule applied to the columns gives exactly the accepted ones: TIC number, TESS sectors used, period, power, number of sectors and part of them that agrees, scatter, accepted or not and why, inside the likelihood box or not. The second table marks the light curves that were fetched after the model had been frozen |
| `fourth_sample.tsv`, `fifth_sample.tsv` | the accepted ones (from the unrounded values the gain of the second set over the smooth curve is 23.2) |
| `other_orbits.tsv` | orbits not from Gaia that may be passed on: APOGEE (10), LAMOST (5), TESS eclipses (37), with rotation periods; two APOGEE binaries without the period of McQuillan et al. 2014 |
| `sb9_own_periods.tsv` | our rotation periods of 16 SB9 systems; their orbits are fetched |
| `gaia_orbits_other_spins.tsv` | 27 Gaia orbits with rotation periods from K2, ASAS-SN and ZTF; three without the period of McQuillan et al. 2014: the secondary list of Sec. V and Table S2; 13 of them had been in an earlier comparison with K2 periods |
| `tess_eclipsing.tsv` | 65 TESS eclipsing binaries of Hobson-Ritz et al. 2025 with P_orb 4-25 d and absolute tabulated eclipse-timing proxy >= 0.10 (an approximation to abs(e cos omega)) |
| `gaia_photometric.tsv` | all 2,581 binaries with the cuts of the main sample, e 0.18-0.60 and a rotation period from Gaia's own photometry; the period of the TESS survey where it has one |
| `tess_sectors.tsv` | main sample, in the order of `stars.tsv`: number of TESS sectors behind the survey's period, number of listed sectors with reported half-period probability >= 0.80, the survey's flag for doubled periods, the periods of the sectors before doubling and the survey's probability that each is half of the true one |
| `missed_main.tsv`, `cut_query.tsv`, `no_parallax.tsv` | Gaia orbits missing from the samples, see above |
| `sb9_left_out.tsv` | the seven SB9 systems with periods of the TESS survey that met the cuts of the test on orbits not from Gaia. We left them out as a class, because we had looked at SB9 orbits with these periods before; the ratios of two of them (3006, 1934) had not been in that count. Their orbits are fetched |
| `sb9_survey_periods.tsv` | the 24 SB9 systems of that earlier count (G2 of Table S2), with the period of the TESS survey and a mark for stars of the first half; their orbits are fetched |
| `decisions.tsv` | list of all recorded decisions and trials, to Table S1 |
| `other_orbits_temperature.tsv` | orbits not from Gaia: whether our tables had a temperature for the primary |
| `recovery_k2.tsv`, `recovery_kepler_field.tsv` | 220 Gaia binaries with a rotation period from K2, and 115 in the Kepler field whose periods are fetched; whether the TESS survey has a period for them |
| `tess_periods_kepler_field.tsv` | periods of the TESS survey for 3,694 matches to the Kepler catalogues of Santos et al. 2019, 2021 (3,692 distinct KIC identifiers); the Kepler periods are fetched |
| `calibration.tsv` | published and own rotation periods of 147 calibration stars |

## Not in this package: fetched by `fetch_tables.py`
| source | VizieR | used for |
|---|---|---|
| Santos et al. 2019, 2021 | J/ApJS/244/21, J/ApJS/255/17 | comparison of TESS with Kepler periods (Sec. II); 115 of the 335 binaries of the recovery test (Secs. III, V) |
| McQuillan, Mazeh and Aigrain 2014 | J/ApJS/211/24 | rotation periods of five binaries, two of them among the 58 of Sec. V |
| Lurie et al. 2017; Windemuth et al. 2019; Kjurkchieva et al. 2017 | J/AJ/154/250; J/MNRAS/489/1644; J/AJ/154/105 | 91 Kepler eclipsing binaries: Sec. V, Table III, black points of Fig. 1(b) |
| SB9, Pourbaix et al. 2004 | B/sb9 | orbits and spectral types of 16 systems, 14 of them among the 58 of Sec. V; orbits of the seven systems left out and of the 24 of the first count |

`gaia_queries.py` holds the queries to the Gaia archive and says how each table was made from the answers.

## Programs
| program | gives | time |
|---|---|---|
| `spinladder.py`, `branches.py` | modules, unchanged since the model was frozen: box, scatter, smooth curve, tidal components; the three branches | |
| `inwindow.py` | module: shares and fractions inside the box | |
| `2_fits.py quick`, `2_fits.py abrupt` | smooth curve and the earlier form of the model with constant heights ("ladder"); one fit with sharp transitions at fixed e | 1 min each |
| `3_other_samples.py`, `8_fourth_sample.py` | scores of the earlier form as fixed beforehand (`frozen.json`) | 1 min |
| `6_first_checks.py` | Table II | 1 min |
| `7_periods.py` | comparison of rotation periods; calibration | 1 s |
| `11_branches.py` | fits of the model and of the constant-weight model to each half and to both (writes `branches.json`) | 6 min |
| `12_torque_bound.py` | smallest torque of Sec. VI | 1 s |
| `13_shares.py` | Tables I and III, Fig. 1(c) (writes `shares.json`) | 3 min |
| `19_later_search.py` | gains with the best fits found in a later search (`later_fits.json`), beside the first fits; `19_later_search.py search N PROCESSES` repeats the search | 1 s; hours |
| `14_counts.py` | eclipsing binaries and Gaia's own periods on and between the groups | 1 s |
| `15_selection.py` | the tests of selection | 1 min |
| `16_frozen_test.py` | the frozen test on the second set of new stars | 10 s |
| `17_descriptive.py` | numbers that describe samples and model | 2 s |
| `20_added_checks.py` | missing orbits, orbits without a parallax, binaries flagged for period doubling by the survey, SB9 systems left out, systems without a temperature; `20_added_checks.py refit` fits the main sample with the missing binaries | 5 s; 10 min |
| `21_history.py` | numbers of Tables S1 and S2 that no other program prints: the checks set for the first set on models L and P, subsets of the 58, model P against the model of the paper, counts at each stage | 1 min |
| `registration/check.py` | compares texts, programs and parameters with the checksum records | 1 s |
| `18_check_tables.py` | check: the rule applied to the shipped columns returns exactly 370/354 and 271/251 binaries | 1 s |
| `fetch_tables.py`, `tables.py` | gets the tables of other owners into `input/`; module that reads them | 2 min |
| `gaia_queries.py` | the queries to the Gaia archive | |
| `figure.py OUT.pdf` | Fig. 1 | 10 s |
| `measure_spin.py` | the period rule, for one star from TESS files | |

`branches.json` holds the frozen model and both alternatives; the scores of this model against the two alternatives use them everywhere in the paper, except where the later constant-weight fit is explicitly named in Sec. III or the abstract. The vectors of that search stand in `later_fits.json`: from the same number of random starts for each description, the constant-weight fit improved, the model came back to the frozen fit, and the smooth curve to nearly the same log likelihood (328.59 against 328.58, by a fit in which the Student part is the broad and the Gaussian part the narrow one). "Constant shares" in the unchanged `branches.py` means constant weights before the cut in R; the shares inside the box can then still vary with e. The model, the modules, the period rule, the limits and the program of the test were fixed at 02:57 UT on 27 December 2026; SHA-256 of `branches.json`: 
`branches.json` e73e5b6d8a952f4539a17686d32196cb39008f3691315431818ef020302f8046
`branches.py` 99de04715f8c7a88fd10f44b1f2fe49fef7629525442ed6b93e9dd0ebd659cd4
`spinladder.py` 0e11e6eb525acd1b575d7c7d1b7fbf23bbabf61811120ec887a13aa6be66c0f3

`frozen.json` holds the earlier form of the model, fixed before the other samples were scored with it; it was fitted without the normalisation on the box, which was added to the scores afterwards.

## Choices made in reading the tables
Gaia: the extinction `ag` is applied to M_G, the parallax bias of the archive is not subtracted; no cut in significance or flags; where the archive also lists an astrometric orbit of the same star, the velocity orbit is used. To reproduce the main sample, apply M_G > 2.5 before rounding M_G; use the precision of `stars.tsv` for orbital period, eccentricity error and temperature. For the likelihood use the printed eccentricity and the ratio of the two printed periods, not the separately rounded R.
TESS survey: the adopted period is used, also where the survey doubled it. The survey flags 844 of the 2,067 binaries for period doubling. We infer likely doubling from the published sector probabilities, not from individual correction flags. We count listed sectors with reported half-period probability >= 0.80: 833 of the 844 have at least one, 299 have all, and 11 have none. This is our reconstruction, not the full procedure of Boyle et al. (Sect. IV.3). Doubling just those sector periods and averaging with weights 1/P^4, with P the corrected sector period, recovers each of the 844 adopted periods within 0.4 %.
Kepler eclipsing binaries: rotation period P1min of Lurie et al. (the autocorrelation period for 25 of 91); e from the maximum-likelihood table 4 of Windemuth et al., else from Kjurkchieva et al.
SB9: the first orbit listed. APOGEE: unimodal, at least 5 visits, K above 1 km/s. Orbits not from Gaia: error of e below 0.05 or not given.
TESS eclipses of Prša et al.: the two-Gaussian columns, morphology below 0.5, |w2-w1|/(w2+w1) below 0.7 (the last also for Kostov et al.). K2: for stars with several campaigns one campaign, not a mean.
Own periods: frequency step 1/324 per day, that is 1.5 % at 5 d, 3 % at 10 d and 4 % at 13 d; never doubled.

## exploration/
Fits of a tidal friction whose factor has a peak on one side of rest (model P), and of simpler laws, to the main sample, and their scores on further samples, among them checks set before the periods of the first set of new stars were extracted (Table S2). One of these fits scores higher on the main sample than the model of the paper (Sec. III, Table S1, row 2). We do not rely on their parameters and give no error bars for them: the likelihood depends on the grid of spins, on the number of nodes for the spread of the friction and on which stable spin is chosen. The comments in these programs number equations and sections of an earlier draft. Run from this folder, for example `python exploration/9_position_in_fourth.py`.

## Sources and credits
- Gaia DR4 (`nss_two_body_orbit`, `gaia_source`, `vari_rotation_modulation`): ESA, Gaia DPAC, CC BY-NC 3.0 IGO.
- TESS All-Sky Rotation Survey, Boyle, Bouma and Mann 2026, doi:10.5281/zenodo.19917941, CC BY 4.0 (periods, periods of single sectors, their probabilities and the flag for doubling); marks from Pinsonneault et al. 2026, doi:10.5281/zenodo.25397634, CC BY 4.0.
- TESS light curves from MAST at STScI (QLP, Huang et al. 2020; TESS-SPOC); all rotation periods "of this work" were measured in them.
- SDSS DR17 value-added catalogue APOGEE_THEJOKER v1.2, Price-Whelan et al. 2020, public domain; funding for SDSS-IV was provided by the Alfred P. Sloan Foundation, the U.S. Department of Energy Office of Science and the Participating Institutions, www.sdss4.org; full acknowledgement in the paper.
- LAMOST binaries, Ye et al. 2026, ApJS 282, 55, doi:10.12149/101653, CC BY 4.0.
- TESS eclipses: Prša et al. (2022), *TESS Eclipsing Binary Stars. I. Short-cadence Observations of 4584 Eclipsing Binaries in Sectors 1–26*, ApJS 258, 16, [DOI](https://doi.org/10.3847/1538-4365/ac324a); Kostov et al. (2025), *The TESS Ten Thousand Catalog: 10,001 Uniformly Vetted and Validated Eclipsing Binary Stars Detected in Full-frame Image Data by Machine Learning and Analyzed by Citizen Scientists*, ApJS 279, 50, [DOI](https://doi.org/10.3847/1538-4365/ade2d8).
- Hobson-Ritz et al. (2025), *Tidal Synchronization of TESS Eclipsing Binaries*, ApJ 990, 124, [DOI](https://doi.org/10.3847/1538-4357/adf10d).
- K2: Reinhold & Hekker (2020), *Stellar rotation periods from K2 Campaigns 0–18*, A&A 635, A43, [DOI](https://doi.org/10.1051/0004-6361/201936887).
- ZTF: Chen et al. (2020), *The Zwicky Transient Facility Catalog of Periodic Variable Stars*, ApJS 249, 18, [DOI](https://doi.org/10.3847/1538-4365/ab9cae).
- The sources from TESS eclipses through ZTF above are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); we selected and joined rows, rounded some values, computed ratios and estimated eccentricities from eclipse measurements.
- ASAS-SN rotation periods: ASAS-SN catalogue of variable stars, Shappee et al. 2014, ApJ 788, 48, and Jayasinghe et al. 2018, MNRAS 477, 3145.
- Kepler rotation periods: McQuillan, Mazeh and Aigrain 2014, ApJS 211, 24 (fetched).
- Rowan et al. 2022, MNRAS 517, 2190, ASAS-SN eclipsing binaries: colours used to sort out stars that are not Sun-like; no row of it is in this package. Nine of its orbits had been listed in an earlier form of the supplement and were never used in the paper.
- This research has made use of the VizieR catalogue access tool, CDS, Strasbourg, France (DOI: 10.26093/cds/vizier).
