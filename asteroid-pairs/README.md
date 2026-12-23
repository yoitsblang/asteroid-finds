# Asteroids with two names, asteroids split in two, and how fast the halves spin

> **Updated 23 December 2026** with a check by NASA's TESS space telescope. One spin was wrong and is corrected: 178457 turns in 5.033 hours, not 12.6085. It belongs to a known pair and is not part of the claim in section 3. A first batch of 56 double listings went to the Minor Planet Center on 23 December; it has not decided on them yet.

Results from the Minor Planet Center catalogue of 22 December 2026 (1.6 million orbits), its raw measurements, and NASA/JPL Horizons.

## 1. 643 asteroids listed under two names
**In the 22 December 2026 catalog, 656 pairs of names (643 asteroids) each fit one orbit to normal measurement error. The Center's lookup linked none of them that day.** Most involve a name from 2026, so the Center may already be working through them.

- 916 pairs of names (901 asteroids) pass the basic test. 656 also pass every stricter check: 530 from the first search and 126 from a wider search the same evening.
- The newer sighting came mostly from WFST in China (573), Pan-STARRS in Hawaii (158), the Rubin Observatory in Chile (101) and Mount Lemmon in Arizona (51).
- In 6 of the 656, both names come from sightings in 2023 or earlier: 2006 SX467 = 2014 OH148; 2005 UF567 = 2019 QP66; 2006 SD467 = 2020 OA123; 2015 RH162 = 2022 QC298; 2005 UR566 = 2023 QJ28; 2006 SR467 = 2023 TF67. That dates the sightings. It does not show how long the names sat unlinked.
- Example from the 916: 2026 HF26, logged as new by Rubin in April 2026, is (706) Hirundo, known since 1910. It is not among the 656, because one early season of Hirundo has a single night.

| Check | First search | Wider search |
|---|---|---|
| Pairs of names that pass | 737 | 179 of 641 |
| Invented partner on the same orbit | 40 of 40 pass | not repeated |
| Invented partner that is a chance neighbour | 1 of 230 passes (second check: 0 of 60) | 0 of 200 pass |
| Brightness within 0.5 magnitude, which the test never uses | 98% (unrelated: 34 to 37%) | 94% (refused pairs: 31%) |
| Brightness off by more than 1 magnitude | not counted | 0 of 179 (refused pairs: 40%) |
| NASA's orbit | 15 of 15 inside, where its error is under 2 arcminutes | 8 of 8 inside, wherever it gives an error |
| Refitted with separately written code | 714 of 737 agree | 171 of 179 agree |
| Strict ones held back over doubts | 22 | 23 |

**Two predictions for the wider search missed.** 200 to 300 passes were expected and 179 came. At least 95% were expected to agree in brightness and 94% did.

**What the test cannot rule out:** two pieces of one asteroid that split so recently that they are still within a few arcminutes of each other. A second checker's invented twins at that range often passed. Such cases are rare, about one at most in the first search by that checker's estimate.

**What went wrong on the way:** the first control failed (54 of 80 near misses passed, fewer than 8 expected). Most near misses turned out to be real double listings and the first count of lucky matches was too high. Both were redone under a rule written first.

## 2. 61 asteroid pairs that are not in the public lists checked
**61 pairs of main-belt asteroids, absent from the public lists checked, have orbits that converge to within 1 m/s at the same place on the orbit in the last 300,000 years.** The usual explanation is one asteroid that broke in two. These runs do not prove that.

- 41 strong (50 or more of 100 runs converge) and 20 fair (20 to 49). 9 weak ones (5 to 19) are kept apart and not counted.
- 14 have a best age under 10,000 years. Youngest strong one: (48514) 1993 FN22 and 2014 QS487, about 2100 years.
- **Some may not be new.** A 2026 conference abstract (Kyrylenko, EPSC2026-975) claims 50 uncatalogued pairs in the inner belt and names almost none. 49 of these 61 are in that region. So this is a list of pairs I could not find published, not a claim to be first.

| Check | Result |
|---|---|
| Simulator against NASA after 400 years | within about 0.01 degree |
| Invented partners at the same distance | 0 of 94 converge (second check: 0 of 60) |
| Unlisted real pairs in the same search | 97 of 263 converge |
| Ages of 7 pairs redone with a second, separate simulator | all within 10% |
| Known pairs with a published age under 100,000 years | 21 of 31 found (68%; at least 80% was predicted, so this missed); 19 of those within a factor 1.5 of the published age |

The last row means the test overlooks some real pairs. It does not weaken the ones it finds. Ages are rough, because the push from sunlight was guessed and not measured.

## 3. The bigger halves of the split pairs spin fast
**Of the 61 new pairs, 8 bigger halves gave a clear spin, and all 8 turn once in 2.9 to 5.6 hours. Among ordinary asteroids of the same size and place with a clear spin, 20 of 61 do.** The chance of that by luck is 0.0004. The leading theory says these pairs form when sunlight spins a rock up until a piece comes off, which leaves the big half spinning fast. The search for pairs never used spin, so this is separate support that the new pairs, as a group, are real.

- The two pairs with the smallest size gap spin slowest of the eight, as the theory says.

![Spins of the bigger halves](spin_chart.png)

- **19 spins have no published value** in the two indexes checked (SsODNet, and the October 2023 lightcurve database): these 8, 6 bigger halves of known pairs, and 5 smaller halves. List: `spins.tsv`.

| Check | Result |
|---|---|
| First test on known pairs | 13 of 17 right (76%), under the 80% required, so the rule was tightened |
| Fresh test on 58 random asteroids with known spins | 42 of 44 detections right (95%) |
| Known smaller halves, measured without looking first | 3 of 3 match a published dedicated measurement |
| Same period from each half of the data | 4 of the 8 identical, 3 supported by both halves, 1 shaky (2001 KS19) |
| Known pairs through the same tool | 11 of 15 spin fast |

**TESS check (23 December 2026).** I measured the same asteroids in the raw pictures of NASA's TESS space telescope, which stares at one field for weeks. The spin was not given to the program beforehand.

- **Of the 11 spins TESS could look at, 8 are confirmed, 1 was wrong (178457) and 2 gave no clear answer** (77592 and 122074). The other 8 were too faint or never in view.
- Four of the 8 bigger halves behind the claim above are among the confirmed ones: 28646, 46319, 46680 and 97868.
- **New from TESS, all bigger halves of the 61 pairs:** 152737 turns in 2.445 hours and 183922 in 6.02 hours. (48514), from the youngest strong pair, shows 15.60 hours in one visit. That is slow, so it counts against the pattern. (356713) shows 2.004 hours in one visit, with the shape not checked. I found no published spin for any of the four.

**Weak points.** Eight is a small number. If all spins slower than one turn per 24 hours are left out, the chance by luck rises to 0.02, and to 0.05 for a 12-hour cut. One new pair, (47387) 1999 XF103, has a published slow spin of 26.4 hours that these data could not confirm or refute. One smaller half, (541818) 2012 AX10, came out at 25.7 hours against 55.35 published, so it is left off the list.

## Tested without an answer: color
Two pieces of one rock should have the same color. The public data are too thin to tell. Known pairs were not clearly closer in color than shuffled ones (p = 0.07 to 0.14), and only 1 of the 61 new pairs has enough data. This says nothing for or against them.

## Files
 `double_listings.tsv` (the column `solid` marks the 656), `new_pairs.tsv`, `spins.tsv`.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed. Data: Minor Planet Center, NASA/JPL Horizons, SsODNet (IMCCE).*
