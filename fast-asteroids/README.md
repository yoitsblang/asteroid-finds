# 35 asteroids that spin too fast for a loose pile of rock

> **Checked against NASA's TESS space telescope, 23 December 2026.** TESS stares at one field for weeks, so it settles most doubts about once-a-day echoes and the number of bumps per turn.
> - **111 fast spinners are now confirmed by two separate data sets**, the ground surveys and TESS. For 58 of them I found no published spin. The two spins, ground and TESS, agree to 0.05% or better for all 58.
> - **Corrected 23 December 2026:** this said 113 and 60. Checking against the asteroid lightcurve database (LCDB) and [Ďurech and Hanuš (2026)](https://arxiv.org/abs/2610.06082) showed that 106848 was already published (2.199 h), and that 10488 and 34116 most likely have four bumps per turn, so they turn in 2.448 and 4.172 hours. The database also had spins for 30320, 60716, 68303 and 509193 that my first search missed. They are now in the tables.
> - **Secure list (35):** TESS could look at 23. 18 are confirmed, 2 are seen weakly at the right spin, 3 gave no answer. None is contradicted.
> - **The two lower grades (205):** 88 have a clear answer. 61 are confirmed, one (34116) keeps its rhythm but probably has four bumps, 18 turn more slowly than listed (17 with three or four bumps per turn, one with a stronger half wave), and 8 show another period. The other 117 were too faint, unclear or not observed.
> - **How to tell good from bad:** all 18 slower ones swing by less than 0.15 magnitudes. Of those that swing more, TESS confirmed 58 and showed another period for 2.
> - `fast_spinners.csv` has the TESS result for each one. Trust that column over the listed spin. `extra_confirmed_by_tess.csv` has 33 more that had not reached this page and that TESS confirmed at the predicted rhythm (32 are fast, 10488 has four bumps). `new_spins_from_tess.csv` has the 58 new ones as TESS alone measures them, with errors, dates and viewing angles.

![Brightness through one turn, from TESS](tess_curves.png)

*Fifteen of the 58, folded on one turn.*

Most asteroids bigger than about 200 metres are thought to be loose piles of rock. Spin a pile of ordinary density faster than about once in 2.2 hours and it flies apart, unless something besides gravity holds it. Asteroids that break this limit show what that something is.

I searched the brightness records of **all 620,333 numbered asteroids with enough measurements** in the Minor Planet Center's public archive (ATLAS, ZTF, Pan-STARRS, Catalina, Rubin). 35 come out as secure fast spinners. For **27 of them I found no earlier publication of that spin**. Another 205 are likely fast, with the exact spin or the shape still open.

![Spin against size](spin_vs_size.png)

## What the raw data look like
One year of pictures each, folded on the spin. Two humps per turn is what a long rock shows as it tumbles end over end.

![Four examples](curves.png)

## How common they are
Planted fake waves show what share the search finds, so the count can be corrected.

![Rate against size](how_common.png)

- This uses the 66 fast spinners in these four size groups with a swing of 0.3 magnitudes or more. 34 of them are on the "likely" list and not on the secure one. TESS could judge 24 of the big swingers on the two lists, and all 24 are right. Redone with those verdicts, the four rates are 5, 8, 32 and 92 per 100,000 (the chart shows 5, 9, 32 and 96).
- Over the whole belt the rate rises about 20-fold from the largest size group to the smallest. Part of that is a change in the mix: the smallest group holds far more inner-belt asteroids. **Inside the inner belt alone the rise is only about 3 to 5-fold**, and with the secure ones alone it is not significant.
- A rise toward small sizes fits cohesion (weak sticking between grains). It also fits faster spin-up by sunlight, or solid fragments. This does not decide between them.
- **A hint about the outer belt:** beyond 2.82 times Earth's distance one was found, where the middle belt's rate predicts 7.6. My own rule asked for more than 8 before calling it a result. Outer asteroids are darker, so they are larger at the same brightness, which may be the whole reason.
- Compared with look-alikes of the same size, orbit and amount of data, I see no difference between rocky (S) and carbon-rich (C) types, and no excess in the large Nysa family (26, with 19 expected).

## The 35 secure ones
Size runs from bright rock (albedo 0.24) to dark rock (0.06). S is the evidence, a log likelihood gain. "None found" means none in the SsODNet collection of published spins and none in the papers I read.

| Number | Name | One spin | Size, km | Swing, mag | S | Published spin, hours | TESS agrees |
|---|---|---|---|---|---|---|---|
| 748706 | 2013 UL22 | 21.45 min | 0.56 to 1.11 | 0.61 | 70 | none found | not seen |
| 338238 | 2002 TN105 | 26.19 min | 0.66 to 1.33 | 0.36 | 44 | none found | not seen |
| 225120 | 2008 EE82 | 31.37 min | 1.23 to 2.46 | 0.65 | 132 | none found | yes |
| 202159 | 2004 VC7 | 44.65 min | 1.30 to 2.60 | 0.49 | 113 | none found | yes |
| 487727 | 2015 RS93 | 48.53 min | 0.84 to 1.68 | 0.54 | 98 | none found | not seen |
| 473332 | 2015 TD91 | 1.1054 h | 0.68 to 1.36 | 0.50 | 79 | none found | no answer |
| 220986 | 2005 ND29 | 1.1722 h | 1.17 to 2.34 | 0.35 | 111 | none found | not seen |
| 61977 | 2000 RK28 | 1.2107 h | 2.09 to 4.17 | 0.45 | 315 | none found | yes |
| 335433 | 2005 UW163 | 1.2883 h | 0.78 to 1.56 | 0.55 | 74 | known | not seen |
| 324366 | 2006 QC134 | 1.2908 h | 0.97 to 1.94 | 0.37 | 58 | none found | not seen |
| 430203 | 2013 TL139 | 1.3826 h | 1.23 to 2.46 | 0.48 | 176 | other value: 2.074 | yes |
| 196354 | 2003 FL102 | 1.4176 h | 1.27 to 2.55 | 0.62 | 142 | none found | yes |
| 243607 | 1998 WJ42 | 1.5383 h | 1.21 to 2.42 | 0.44 | 52 | known | yes |
| 53470 | 2000 AG16 | 1.5632 h | 2.51 to 5.02 | 0.45 | 390 | none found | not seen |
| 142083 | 2002 QK47 | 1.6136 h | 1.13 to 2.26 | 0.66 | 199 | none found | yes |
| 44145 | 1998 HJ101 | 1.7376 h | 1.81 to 3.62 | 0.42 | 284 | known | yes |
| 162764 | 2000 WJ117 | 1.7557 h | 1.49 to 2.98 | 0.34 | 151 | other value: 2.326, 13.338, 27.546 | yes |
| 253205 | 2002 XT77 | 1.8832 h | 1.38 to 2.77 | 0.50 | 120 | none found | yes |
| 357398 | 2003 UZ228 | 1.9110 h | 0.78 to 1.56 | 0.45 | 65 | none found | not seen |
| 40511 | 1999 RE88 | 1.9522 h | 1.67 to 3.33 | 0.37 | 145 | known | no answer |
| 26193 | 1997 CL20 | 2.0249 h | 2.57 to 5.13 | 0.30 | 220 | known | yes |
| 132298 | 2002 GD2 | 2.0524 h | 1.66 to 3.31 | 0.31 | 104 | none found | weak |
| 324356 | 2006 QU80 | 2.0594 h | 1.20 to 2.39 | 0.32 | 93 | none found | yes |
| 328311 | 2008 HN32 | 2.0624 h | 1.09 to 2.18 | 0.47 | 93 | none found | yes |
| 54818 | 2001 NR | 2.0731 h | 2.13 to 4.25 | 0.30 | 277 | known | yes |
| 86464 | 2000 CU62 | 2.1084 h | 1.46 to 2.91 | 0.41 | 166 | none found | yes |
| 310469 | 2000 SV53 | 2.1168 h | 0.71 to 1.43 | 0.61 | 81 | none found | not seen |
| 41770 | 2000 VV37 | 2.1274 h | 2.87 to 5.73 | 0.44 | 415 | none found | yes |
| 161991 | 1981 EU36 | 2.1404 h | 1.04 to 2.07 | 0.34 | 81 | none found | yes |
| 2565 | Grogler | 2.1495 h | 3.63 to 7.25 | 0.39 | 555 | known | yes |
| 168346 | 1995 SH89 | 2.1524 h | 1.14 to 2.28 | 0.46 | 123 | none found | not seen |
| 214115 | 2004 TO45 | 2.1592 h | 1.07 to 2.14 | 0.31 | 44 | none found | no answer |
| 320867 | 2008 FW137 | 2.1595 h | 1.33 to 2.66 | 0.32 | 92 | none found | not seen |
| 174885 | 2004 BJ76 | 2.1705 h | 1.22 to 2.45 | 0.31 | 98 | none found | weak |
| 253475 | 2003 SJ55 | 2.1816 h | 0.85 to 1.70 | 0.60 | 110 | known | not seen |

`fast_spinners.csv` has all 240, with the strength each needs to stay whole.

**"Secure" means:** the wave stands 14 or more above the best of 10 shuffled copies and 10 or more above every once-a-day echo. Gaia or two ground surveys each show it alone. The swing is at least 0.3 magnitudes, so two humps per turn is by far the likeliest shape. The answer stays the same when any one telescope is left out, where enough data remain (for 748706, 487727, 473332, 243607 and 310469 Pan-STARRS could not be left out).

## How it was tested
| Test | Result |
|---|---|
| Same search on 155,272 asteroids with scrambled brightness | None pass the bar of 14. The highest was 13.9. Scrambling cannot catch faults that repeat in time. |
| 6,361 planted waves in 1,600 asteroids | Of the ones found, the spin is exactly right in 95% and off by a once-a-day echo in nearly all the rest |
| Every night's brightness level left free, to remove slow drift | All the waves stay |
| Separate program with separate positions (JPL), searched near the found spin and in 25 other patches | Same spin for all of them |
| Gaia space telescope alone, 154 strongest cases | 52 show the same wave at odds under 1 in 1,000. Luck would give 0.15. |
| Spins others had already published | 8 of the 35 are recovered. One of them, 44145, was confirmed by others with dedicated telescope time. |

## What is not proven
- TESS followed 18 of them for weeks, but it adds up light for 3 to 30 minutes at a time and most of these are near the limit of what it can see. I know of no larger telescope that followed one of the new ones through full turns in one night. That is the test that counts: when [Novaković and Gutiérrez (2025)](https://arxiv.org/abs/2509.06533) did it for 14 earlier candidates from sparse surveys, 4 were confirmed. The archive has 41770 as bright as magnitude 15.1, and 53470 and 61977 at 16.7.
- **The two fastest, 748706 and 338238, rest on one good season each.**
- 132298, 324356, 161991, 214115, 320867 and 174885 have a swing just above 0.3 and a spin just under 2.2 hours. If they had three humps per turn, they would be ordinary (3.1 to 3.3 hours). TESS shows no sign of that for 324356 and 161991, and only a weak signal for 132298 and 174885.
- Sizes are guesses from brightness. A size can be wrong by a factor of two.
- The likely list contains wrong spins. 849371 is 1.353 h here and 1.393 h in Rubin's list, a once-a-day echo apart.

## Two earlier values explained
- **9942:** listed as 0.995 hours at first, and published as 3.071. TESS shows four bumps per turn and a turn of 1.99 hours, so both were wrong.
- **18265:** published as 21.2 and 47.0 hours. Ground data and TESS both say 1.388 hours.
- **162764:** published as 2.3256 hours from TESS. TESS took one picture every 30 minutes, and 2.3256 hours is what a true 1.7557 hours looks like through that.
- **430203:** published as 2.07395 hours, exactly 1.5 times the 1.3826 here. It is the same wave read as three humps per turn. That search did not look below 2 hours.

## Mistakes I made on the way
- For "already published" I relied on one collection (SsODNet) and a few papers. The LCDB and the newest catalogue held six more. Both are now checked for every asteroid here.
- My first bar (8 above the shuffles) was too low. I had miscounted how many scrambled asteroids had been searched, and only noticed after looking at candidates. I raised the bar to 14 and tested it on four times as many.
- An early test of the confirmation step used the wrong data and was thrown out.
- The first version of the rate had the smallest asteroids twice as high, because the planted waves were weaker than I took them for.
- 88338 and 97172 were on the secure list until a second check found that four humps per turn fit them better.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed. A second Claude session tried to break the result, and its corrections are included. Measurements: Minor Planet Center and the surveys that report to it, Gaia DR4 (ESA/Gaia/DPAC), SsODNet (IMCCE).*

`rules_and_log.md` has the rules written before each step, with every correction. `code/` has the programs. They expect the Minor Planet Center bulk file and paths from the PC they ran on, so read them as a record rather than a package.
