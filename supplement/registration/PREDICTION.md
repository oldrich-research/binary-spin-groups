# PREDICTION, written before the sealed half of the orbits was matched with rotation periods
Relation (found on the look half, 1,076 stars): R = P_orb / P_rot of sun-like stars (Teff 5000-6900 K, M_G > 2.5) in binaries with P_orb = 6-20 d and e = 0.18-0.60 does not follow a smooth function of eccentricity. It stands on three treads and jumps between them.
Orbits: Gaia DR4 nss_two_body_orbit (SB1, SB2, AstroSpectroSB1/2, EclipsingSpectroSB1/2), eccentricity error < 0.05. Rotation: TESS (TARS, Zenodo 19917941, adopted_period, no flag cut). Match: 4 arcsec, 0.4 mag.
Frozen code: code/verdict.py, code/stair.py, code/modes.py, code/steps.py, code/jumps.py, code/tars_match.py (sha256 in PREDICTION.sha256). Run: `verdict.py sealed`.

## Checks on the sealed half (limits are the ones in verdict.py)
A mode of R: e .20-.32 in 1.05-1.13; e .37-.46 in 1.55-1.70; e .49-.57 in 2.18-2.36.
B the mode grows by less than 12, 12, 10 % along each tread (Hut 1981 gives 26, 25, 26 %).
C the jumps lie at e = 0.335-0.385 and 0.455-0.510.
D the staircase fitted on the look half beats the best smooth tide curve (quadratic in ln Hut, two widths, background; fitted on the look half) by lnL > 10, nothing refitted.
E one number r (friction of the component that is nearly at rest in the star's frame over the friction of the others) gives both jumps: r1 = r2 within 2.5 sigma.
F the second thing the reason forces: a fourth step (k = 5) at R = 2.65-3.05 for e .58-.70, denser than its two neighbours. Few stars: weak check.
Failure of the case: D < 0, or more than two of the eleven checks missed. D is the main one.

## Independent source (neither orbit nor spin from Gaia, not from the TARS survey), fixed now, data not yet seen
G eclipsing binaries of Kepler (Lurie+ 2017, AJ 154 250; e from eclipse phases, a lower limit) and of TESS (Hobson-Ritz+ 2025, arXiv 2501.04082): systems with e or |e cos w| >= 0.10, P_orb 4-25 d. Density of ln R on the treads (1.02-1.14, 1.52-1.72, 2.18-2.38) over the density in the gaps (1.18-1.46, 1.78-2.10) > 1.3 (look half: 2.37; smooth curve: about 1).
G2 the same with orbits of the SB9 catalogue (ground spectroscopy) and TESS periods, stars without a DR4 orbit in the look half, e >= 0.18, P_orb 6-20 d.
