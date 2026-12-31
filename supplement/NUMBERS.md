# Reproducing the analyses
Lines marked * need the tables of `python fetch_tables.py`; without them the program says that it skips them.

| where | number | command | line of the output |
|---|---|---|---|
| Sec. II, Table I | 6238, 2137, 2067, 2042; error of e 0.022 | `python 17_descriptive.py` | main sample |
| Abstract, Sec. III | modes 1.08, 1.64, 2.25 | `python 17_descriptive.py` | most frequent R |
| Sec. II | 249 missing among 2550 with the cuts in the affected query, medians and p values; 54, 23 binaries; 2315 without a parallax | `python 20_added_checks.py` | 1; 2 |
| Sec. II | 844 flagged, 299 meeting our all-sector criterion | `python 20_added_checks.py` | 3 |
| Sec. III | -0.2 +- 2.6, +3.1 +- 2.6; +146.0 +- 20.3, +144.0 +- 21.6, +115.0 +- 20.0 (2090) | `python 20_added_checks.py` | the missing binaries; main sample and the missing binaries |
| Sec. III | refit on the 2090 | `python 20_added_checks.py refit` | refit |
| Sec. III | +88 +- 15, +86 +- 16; -2.1 +- 7.4, +1.4 +- 8.8 | `python 20_added_checks.py` | not flagged; all listed probabilities >= 0.80 |
| Sec. II, README | 28032 with the cuts; sum the 33 orbit counts for 623021; sum parts 30-32 for 56252 and subtract the original 50000 for 6252 | `python gaia_queries.py run` | count(*) of the archive |
| Sec. I | 1193 of 2067, 31 of 354, 0 of 251 | `python 17_descriptive.py` | in the table doi |
| * Sec. II | medians 0.97-1.02, 0.95, 0.18; 83-99 %, 74 %, 10 of 397 | `python 7_periods.py` | Kepler period |
| Sec. V | 71 of 77 calibration stars (0.92) | `python 7_periods.py` | calibration stars |
| Sec. III | 680 of 2137, 32 % | `python 13_shares.py` | last line |
| Sec. III | centres, slopes, equal weights, width, scale of the core; halves; slopes of a constant lag | `python 17_descriptive.py` | fit to; constant time lag |
| Sec. III | 54 % in the groups, 18 % floor | `python 13_shares.py` | whole window |
| Table I, Abstract | shares, fraction in the groups | `python 13_shares.py` | main sample |
| Abstract, Sec. III | 146 +- 20, 141 +- 21 | `python 13_shares.py` | main sample |
| Abstract, Sec. III | gains with the best fits found later | `python 19_later_search.py` | best of the later search |
| Sec. III | 69, 58, 72, 67 on the opposite half | `python 17_descriptive.py` | fitted to |
| Sec. III | recovery 35 %, 56 % | `python 17_descriptive.py` | recovery |
| Sec. III (i) | gains in ranges of P_orb | `python 15_selection.py` | A, main sample |
| Sec. III (ii) | odds ratios 12.7, 11.6 (473, 203 stars) | `python 15_selection.py` | B, main sample |
| Sec. III (iii) | 143, 143 to 98, 122 (1992) | `python 15_selection.py` | C, main sample |
| * Sec. III (iii) | +234 +- 22, +219 +- 21; 88 %, 25 % | `python 15_selection.py` | D |
| Table II, Sec. IV | all values | `python 6_first_checks.py` | |
| * Table III | gains, shares | `python 13_shares.py` | new stars; * other orbits; * Kepler |
| Sec. V | 20 of 74, 31 +- 4; -0.1 +- 4.0 | `python 16_frozen_test.py` | not part of the test; e 0.42-0.62 |
| Sec. V | 2380, 370, 354; 2040, 271, 251 | `python 18_check_tables.py` | |
| Sec. V | +37.6 +- 8.8 | `python 8_fourth_sample.py` | ladder-smooth |
| Sec. V | 2040, 271, 251; +23.2, +15.8; 0.77 +- 0.10; 176: +12.3, +6.1 | `python 16_frozen_test.py` | |
| * Sec. V | odds ratios 9.3, 1.0 (22, 10 stars); +13.3, +14.6; +5.6, +18.5 | `python 15_selection.py` | B, C, D, second set |
| * Sec. V | +5.3 +- 3.2 (raw) and +4.3 +- 3.2 (normalised) of 58; one of 59 left out, 31 eclipse orbits | `python 3_other_samples.py` | primary, preregistered; primary sample in the box |
| * Table III, caption | 0.15 +- 0.16 of 14 systems | `python 13_shares.py` | other orbits, e 0.42-0.62, in the groups; the relative shares printed there are a diagnostic, not a measurement: the grouped fraction vanishes in part of the resamples |
| * Sec. V | +0.2 +- 3.6 | `python 13_shares.py` | other orbits |
| * Sec. V | nine of type A or B, six at R near 2 | `python 17_descriptive.py` | SB9 systems |
| * Sec. V, VII | 42:6, 18:5, 361:367 of 2581, ratios and intervals; 219 of 1142 | `python 14_counts.py` | |
| * Sec. V | SB9 left out: seven, five in the box, +7.2 +- 3.1, -2.0 +- 4.3; 22 of 58 without a temperature | `python 20_added_checks.py` | 4 |
| Abstract, Sec. III | friction model over the present one +33.9 +- 11.1 (centre left free: 0.34 more), on finer grids +28.6 +- 10.8; first set +5.6 +- 4.6, second set -1.7 +- 2.7; * orbits not from Gaia +2.1 +- 1.5 | `python 21_history.py` | 3 |
| Sec. IV | +39.1 on the 1076 binaries of the first half | `python 6_first_checks.py look` | lnL steps - smooth |
| Sec. V, Table S2 | +37.6 +- 8.8, +44.5 +- 8.6, +6.9 +- 7.4, 3.4 (186 against 64); +6.8 +- 4.3; +7.7 +- 6.4; 0.3185 +- 0.0081 in full precision (first output, from the rounded table: +7.6 +- 6.4; 0.318 +- 0.008, Table S2); the same pair on the second set -8.6 +- 4.8 | `python 21_history.py` | 1 |
| * Sec. V, Tables S1, S2 | subsets of the 58: 36 with a temperature +7.8, +8.8, +5.2; 27 velocities -0.6; 31 eclipses +4.9; secondary list +4.9 +- 1.9 | `python 21_history.py` | 2 |
| * Sec. V | +6.9 +- 3.3 (raw), +5.8 +- 3.3, density ratio 1.66 of the 58 | `python 3_other_samples.py` | primary, preregistered |
| Sec. V | 147 measured, 77 accepted | `python 7_periods.py` | calibration stars |
| Sec. V | 31, 28, together 56 of the first set seen before | `python 21_history.py` | 2 |
| Sec. V | 2299 and 1960 with a period | `python 21_history.py` | 4 |
| Sec. V | 16 against 5 without the three shared systems; * SB9 4 against 3 of 16 | `python 21_history.py` | 4 |
| Secs. II, VII | 307 stars, 47 against 50 | `python 21_history.py` | 4 |
| Sec. II | texts and checksums of the checks set beforehand | `python registration/check.py` | all records accounted for |
| Sec. VI | 118 | `python 2_fits.py abrupt` | difference |
| Sec. VI | +0.98 at R = 2.3275 | `python 12_torque_bound.py` | fitted centre |
| Sec. VII | stars below 5200 K, P_orb above 13 d | `python 13_shares.py` | 5000-5200 K; P_orb 13-20 d |
| * Fig. 1 | | `python figure.py ladder.pdf` | |
