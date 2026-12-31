# How fast does a star spin when its orbit is stretched?

By our model, about half of the 2,067 close pairs we studied fall into three groups by how often the star turns per orbit, judged by the rhythm of the light. Which group leads changes with how stretched the orbit is. We do not know why.

**How the shares of three groups of binaries with different spin–orbit ratios change with eccentricity**
Oldřich Dvořák, 2026-12-31. Preprint, not peer-reviewed. DOI [10.5281/zenodo.25760088](https://doi.org/10.5281/zenodo.25760088)

The same in plain words, with the numbers and their limits: [English](https://research.oldrich.me/measurements/binary-stars/) · [Czech](https://research.oldrich.me/cs/mereni/dvojhvezdy/)

## In plain words

In a close pair of stars the tides tie the spin of a star to its orbit. On a round orbit they tend to bring it to one turn per orbit. On a stretched orbit the pull changes all the time. Does the number of turns per orbit then change smoothly with the shape of the orbit, or do some values occur more often?

We looked at 2,067 pairs in which the TESS satellite sees the light rise and fall regularly, and took that rhythm for the spin. By our model about half of them belong to three groups near 1.08, 1.64 and 2.25 turns per orbit. Which group leads depends on the stretch of the orbit. In three of our seven ranges, taken from less to more stretched, the first group holds an estimated 98 per cent of the grouped pairs, then the second 72, then the third 66 per cent.

Tides shape how pairs of stars age, and a common model lets the spin change smoothly with the shape of the orbit. We froze our forecast before we worked out the rhythm of the light for a further set; TESS had recorded the light itself earlier. On the 251 pairs that met our conditions it did better overall than one smooth curve fitted to the first sample. One expectation failed: on the most stretched orbits of that set the middle group led, not the fastest. Lurie and colleagues noted hints of clusters near 1.6 and 2.3 in 2017; why they exist is open.

## The numbers

R is the orbital period divided by the period of the light, which we take for the rotation; e is the eccentricity of the orbit (0 is a circle). Stars of 5000 to 6900 K with orbits of 6 to 20 days. The shares are estimates from a mixture model, not counts of known members. Δ ln L says how much better one description fits than another.

| | |
|---|---|
| Peaks of the three groups, turns per orbit (R) | 1.08 · 1.64 · 2.25 |
| Leading group and its estimated share among the grouped pairs | group 1: 0.98 ± 0.02 at e 0.18–0.24 · group 2: 0.72 ± 0.08 at 0.36–0.42 · group 3: 0.66 ± 0.07 at 0.48–0.54 |
| Three groups with changing weights: gain over one smooth curve fitted to the same pairs · over a fit whose weights stay fixed before the selection 0.85 < R < 3.4 | Δ ln L = 146 ± 20 · 141 ± 21; against a better fit with fixed weights, found later, 115.5 ± 19.9 |
| The same on 251 further pairs, both comparisons frozen before | 23.2 ± 6.1 · 15.8 ± 6.4; against the fit found later 16.0 ± 5.6 |
| First test fixed beforehand: an earlier three-group fit against one smooth curve, on the second half of the main sample; Δ ln L of at least +10 demanded | +7.3 ± 14.6, missed; after a later correction +2.6, missed as well |

± is one standard error unless said otherwise.

![Estimated shares of the three groups against the eccentricity of the orbit. In the main sample group 1 falls from nearly all to none, group 2 peaks near eccentricity 0.4, group 3 grows from an eccentricity of about 0.4 on. In the second new set group 2 leads at the largest eccentricities.](figure.png)

Graph (c): estimated shares of the three groups as the orbit gets more stretched. Filled circles: main sample. Open squares: 354 new pairs, already opened when this model was fitted. Open triangles: the 251 pairs of the frozen test. Lines: the model. Left and middle: the pairs themselves, with their own signs; red the three groups, dashed the smooth law of a common tidal model.

## What this does not show

- Why the groups exist is open. The paper does not show that any star passes from one group to the next.
- The grouping itself is not new; a table by Pinsonneault and colleagues, published on 18 December 2026, contains the groups as well. New is the measurement of how the shares change.
- The first test fixed beforehand missed its threshold. By the rule we had written down with it, the idea was to be given up only if the lead turned out negative or more than two of eleven checks failed; the lead was positive and exactly two checks failed. On the most stretched orbits group 3 led in the first new set of 354 pairs, but not in the frozen test on 251. That test alone does not establish that the changing shares make the difference.
- We chose the form of the model after we had seen the main sample, so its leads there are no test; only the 251 pairs test it. An earlier model of ours, built on preferred rates of spin set by tides, fits the main sample better still, by 33.9 ± 11.1 on the same score. Its score depends on details of the calculation, so we do not rely on it. It was not one of the two alternatives fixed for the test on the 251 pairs. We compared the two models on the new sets only afterwards; neither clearly won. The supplement lists our decisions, when we took them and what we had seen by then.
- The Gaia archive returns at most 50,000 rows per query. Only after the analysis did we notice that one of our results had been cut off at that limit: another 23 pairs would have qualified beside the 2,067 we used. With them, and nothing fitted again, the leads in the third row of the table become 146.0 ± 20.3 and 144.0 ± 21.6, and 115.0 ± 20.0 against the better fit found later. This is an addition, not a new test. For 844 of the 2,067 pairs the TESS survey says that it doubled a measured period; without these pairs the groups take the lead in the same order.
- Only pairs with a regular change of light are counted, and the rhythm of the light need not be the spin. Short periods are easier to find; our tests do not exclude every effect of that kind. For orbits longer than 13 days and for stars below 5200 K the groups are weak or absent. Rotation periods from Gaia’s own light measurements show no clear excess in these groups; those agree with TESS within 10 per cent for only 219 of 1,142 common stars. 58 systems with orbits from other sources do not tell the fit with changing weights from the one with fixed weights. Before that test we left out seven further systems, because we had already looked at systems of their kind; with the five of them that qualify the result is no clearer.

## Recompute the numbers

```sh
cd supplement
pip install numpy scipy matplotlib
python fetch_tables.py
sh all_numbers.sh
```

You can leave out fetch_tables.py, which gets the tables of other owners: everything else still runs and says which numbers it skips.

## Files

| path | content |
|---|---|
| `paper.pdf` | the paper, 11 pages, in English |
| `figure.png` | Fig. 1 of the paper |
| `supplement/` | Star tables, target lists, frozen test, list of decisions, texts of the checks set beforehand, programs; its README says what each file is |
| `source/` | LaTeX source |
| `CITATION.cff` | machine-readable citation of the paper and its data |
| `LICENSE`, `LICENSE-GAIA.txt` | licences, see below |

The archived version is the Zenodo record; the files of the [release](https://github.com/oldrich-research/binary-spin-groups/releases/tag/v1) are the same byte for byte.

## How to cite

```bibtex
@misc{dvorak2026binaryspingroups,
  author    = {Dvořák, Oldřich},
  title     = {How the shares of three groups of binaries with different spin–orbit ratios change with eccentricity},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25760088},
  url       = {https://doi.org/10.5281/zenodo.25760088}
}
```

## Licence

Paper, programs and results: [CC BY 4.0](LICENSE). Inside the supplement another licence holds for the tables listed in LICENSE-GAIA.txt: contains data of ESA's mission Gaia, processed by the DPAC, distributed under [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/); credit: ESA, Gaia DPAC. Not for commercial use without ESA's permission. See [LICENSE-GAIA.txt](LICENSE-GAIA.txt). Data of other owners stay under their own terms (README of the supplement).

## Use of AI, contact

Large language models were used in collecting and comparing the tables, in the computations, in a second analysis with separately written programs and in drafting the text; the author directed the work and takes full responsibility for its content (statement in the paper). Corrections and questions: research@oldrich.me
