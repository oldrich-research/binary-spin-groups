# PREREGISTRATION of the third sample (internal)
Written before any ratio P_orb/P_rot of the stars below was computed. Only their numbers, e, P_orb and temperatures have been looked at.

## What is tested
Three frozen descriptions of ln R(e), R = P_orb/P_rot, fitted to 2,067 stars with Gaia DR4 orbits and TESS spins (both halves): the smooth curve (quartic in e, 10 numbers), the ladder (three constant heights, rung drawn with odds that change with e, 11 numbers), the friction peak (one friction function of tidal frequency over spin with one peak, star-to-star spread of its strength, 9 numbers). Parameters: data/frozen_params.json ("both"), data/frozen_theory.json ("below"). The form of the last two was chosen after both halves had been seen. Nothing is refitted here.

## Primary sample: orbits that are not from Gaia
Velocities: APOGEE DR17 (The Joker, unimodal, >= 5 visits), LAMOST (Ye+), SB9. Eclipses (e from phase and widths of two eclipses): TESS (Prsa+ 2022), TESS Ten Thousand (Kostov+ 2025). P_orb 6-20 d, e 0.18-0.62, e error < 0.05 where given; Teff 4900-7000 K or unknown, not giants. Stars of the main sample and the Kepler eclipsing binaries are out.
Spins: published (TARS, Kepler, K2, ZTF, ASAS-SN), else measured by us from TESS full-frame light curves (code/spin_measure.py) with this rule fixed on 150 calibration stars: strength > 0.35, period < 13 d, at least two sectors with >= 60 % agreeing, rms > 0.0007. On the calibration stars the rule gives the published period within 15 % for 90 %, median ratio 1.004.
Left out because their ratios were seen in an earlier histogram: 7 SB9 orbits with TARS spins. Eclipsing binaries whose ratio lies within 1 % of 1, 2 or 3 are dropped (light locked to the orbit). ASAS-SN orbits (fits to sparse light curves) are reported apart and do not count.

## Expected and demanded
Expected number: 22 with published spins, 60 to 200 with own spins. Expected gain of the ladder over the smooth curve, if the steps are real: +8 +- 4 for 80 stars, +12 +- 5 for 120, +18 +- 6 for 180; if the smooth curve is real: -4 +- 4, -6 +- 5, -9 +- 6. The friction peak: +3.5 +- 5, +5 +- 5, +7 +- 6 against -6, -9, -14.
**Demanded (T1): lnL(ladder) - lnL(smooth) >= +5 with at least 60 stars.** Below 0: the steps fail outside Gaia. Between 0 and +5: undecided.
T2: lnL(friction peak) - lnL(smooth) > 0.
T3: density of ln R on the rungs (1.02-1.14, 1.52-1.72, 2.18-2.38) over the gaps (1.18-1.46, 1.78-2.10) >= 1.3.
Likelihoods are normalised on the window 0.85 < R < 3.4 only up to a term that is equal in the three descriptions to better than 0.01 per star; the exact normalisation is reported beside it.

## Secondary sample (weak): 27 Gaia orbits of new stars with spins from Kepler, K2, ZTF, ASAS-SN
Expected +2.5 +- 2.4 if real, -2.4 +- 2.3 if smooth. Demanded: > 0. K2 and Kepler matches of Gaia orbits have been looked at by the referee, so this sample is not blind for the team.
