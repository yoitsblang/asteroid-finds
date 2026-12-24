# Two asteroids that eclipse themselves

**In short.** (16941) 1998 GR7 and (6916) Lewispearce are listed as single rocks. Twice per turn a part of each one disappears behind the other part. So each is a double: two bodies, or two lobes, that always show each other the same face. Light and positions together favour two separate bodies. A pair that touches is not ruled out. For (16941) the case is strong, for (6916) it is very probable.

The Gaia team had both on its lists of candidates first, because their light wobbles. New here are the eclipses, seen by two other telescopes.

![Brightness of 16941, Lewispearce and Brendelia over one turn](eclipses.png)

*Dots: the TESS space telescope. Blue: the published one-body shape. Red: two bodies. Seen edge-on, the light of (16941) falls to about half twice per turn. Seen from 21 degrees off, it follows the one-body shape, because nothing gets covered.*

| | (16941) 1998 GR7 | (6916) Lewispearce |
|---|---|---|
| Parts that hide each other | **yes** | **yes** |
| Two separate bodies | favoured, touching not ruled out | very probable, touching not ruled out |
| One turn, from the dips alone | 25.344 +- 0.001 hours | 23.474 +- 0.004 hours |
| TESS, edge-on | 22 January to 18 February 2020 | 4 to 18 November 2022 |
| Dips seen | 45 of 45 | 25 of 25 (whole month, separate program: 48 of 48) |
| Light lost in the two dips | 0.57 and 0.47 magnitudes | 0.37 and 0.28 magnitudes |
| Size of the smaller body, bigger = 1 | about 0.7 (0.6 to 0.9) | 0.5 to 1 |
| Distance between the centres, if separate | 3.5 to 5 radii, 35 to 50 km | 3.1 to 5.7 radii, 19 to 35 km |
| Density, if separate | 0.7 to 2.1 g/cm3 | 0.6 to 3.7 g/cm3 |
| Gaia's wobble | 17.1 +- 2.9% of the radius | 20.2 +- 3.4% of the radius |

"Radius" means the radius of one ball with the volume of both. Kilometres come from the listed sizes, 20 and 12 km. The period is as seen from Earth in that month. Light lost is measured against the same pair uncovered.

## A second telescope sees it too

ZTF in California photographs the sky every few nights. I took the pair exactly as TESS shows it, worked out how much light it should lose at each moment ZTF looked, and compared. 1 means exactly as foretold, 0 means nothing there.

| | My program | A separate program | Points in a foretold loss | As good by turning the body wrongly |
|---|---|---|---|---|
| (16941) | 1.02 +- 0.08 | 1.11 +- 0.08 | 12 or 13, on 10 nights | 0 of 200, both times |
| (6916) | 1.20 +- 0.16 | 0.94 +- 0.14 | 5 on 5 nights, or 10 on 10 | 0 of 200, both times |

![ZTF light against the published one-body shape](ztf.png)

*Red: seen from the side. Grey: seen from more than 25 degrees off. For (6916) only a few points fall into the dip.*

ZTF looked in the same season as TESS. So it is new data, but not a new angle.

## Could it be one body after all?

A separate AI program tried three times to sink this. The light curves alone are not enough: a rounded body of exactly the right form can copy them, about 1.5 x 0.9 x 0.8 radii. So it made a fair test. Both sides got the same free shape. The only difference is whether the two parts may cover and shade each other. Lower is better.

| All light: TESS, Gaia, ZTF | (16941) | (6916) |
|---|---|---|
| No covering | 464 | 361 |
| With covering | **235** | **272** |
| Best gain when the covers are put at 10 wrong moments | 1 | 2 |
| A ZTF season the fit had not seen: without, with | 127, **66** | 137, **105** |

So the covers are real. Then Gaia's positions were added, because they say where the light sits:

| Light and positions together | (16941) | (6916) |
|---|---|---|
| One rounded body | about 464 | about 354 |
| One body with a waist | 258 | 265 |
| Two touching bodies | 209 | 253 |
| Two separate bodies | **192** | **240** |

A rounded body moves its light by at most 2% of the radius per turn. Gaia measured 17% and 20%. Two touching bodies come close, if each is about twice as long as wide. That is why I don't rule them out.

More reasons:

- The dips are there in both halves of the month, and in even and odd turns.
- They vanish when we don't look edge-on: (16941) in 2018 from 21 degrees off, (6916) in 2025 from about 55 degrees off.
- (761) Brendelia, a known double, shows the same picture.
- 23 other long asteroids seen within 12 degrees of edge-on, 8 of them picked because Gaia once saw them suspiciously faint: none has narrow dips with corners.
- For (16941) the two bodies fitted to TESS also foretell which way Gaia's light is shifted, and by how much: (-16, -3)% of the radius, measured (-17, -4)%. For (6916) TESS can't tell which side the smaller body is on, so there it only agrees.

## How they were found

1. As an asteroid turns, its light does not come exactly from its centre of mass. Seen from Gaia, that point draws a tiny circle, a few kilometres wide.
2. For 4,306 asteroids with a known shape model (from the DAMIT archive) I asked: does the light circle exactly once per turn, fixed to the body? For 43 the known spin beats all of about 15,000 other rates. Chance gives 0.4. The list is [wobble_with_spin.csv](wobble_with_spin.csv). Four of them are locked doubles known before: (761) Brendelia, (1313) Berna, (4337) Arecibo and (16974) Iphthime.
3. The light sits near the long axis of the shape model: 25 degrees away on average, where chance gives 45. The search did not use that.
4. A wobble alone fits a locked pair, two touching bodies or one very lopsided body. So I looked at seven of the 43 with TESS. A pair must cover itself twice per turn when seen edge-on. The rule was written down before I saw any curve.

## Does Gaia's light really follow the shape?

Three asteroids were photographed from close by. Their true shapes say how far the light must move.

![Measured against foretold wobble for Ida, Gaspra and Eros](real-shapes.png)

Measured over foretold: **Ida 0.99 +- 0.16, Gaspra 1.00 +- 0.31, Eros 1.06 +- 0.22.**

## The other candidates

| Asteroid | Turn | Wobble | What the brightness says |
|---|---|---|---|
| **(7065)** | 48.5 h | 34 +- 5% of the radius | The best case still open, too much for one simple body. Neither TESS nor ZTF saw it edge-on. It needs the shape model that fits the brightness slightly worse. Next chance: October to December 2029. |
| (11911) | 27.1 h | 13.6 +- 2.1% | Gaia saw it 0.27 magnitudes too faint once when in line, ZTF saw nothing much from 6 degrees off. Never in a TESS picture. |
| (3099) Hergenrother | 25.7 h | 16.3 +- 3.6% | Too faint once in Gaia. No dips from 12 degrees off. Not on Gaia's lists. |
| (10913) | 137.7 h | 2.2 km (its size is a guess) | One of six Gaia moments in line too faint, ZTF shows nothing. |
| (101890) | 24.7 h | 15.2 +- 3.1% | **No dips** in 26 turns seen by TESS from 7 degrees off. ZTF points in line are up to 0.3 magnitudes too faint, also when nothing should be covered. I don't understand it. |

A single too-faint moment proves little: 72 of 925 ordinary asteroids have one.

## Who was first

- **The Gaia team** published the wobble candidates. (16941), (6916), (7065), (11911), (10913) and (101890) are on the list of [Data Release 4](https://arxiv.org/abs/2612.04628) (718 asteroids). Four of them, among these (16941) and (6916), are also on [the 2026 list by Liberato and others](https://arxiv.org/abs/2605.22702). They saw that wobble and spin often agree, and read that as locked doubles. So neither asteroid is a new candidate.
- [Liberato and others (2024)](https://arxiv.org/abs/2406.07195) compared 11 asteroids with their shape models. [Tanga and others (2023)](https://arxiv.org/abs/2206.05561) followed the wobble of Arecibo and of Lutetia.
- The shape models are from DAMIT (Durech, Hanus and others). TESS pictures are from NASA's archive, ZTF brightness from the Fink service. The fly-by shapes are by Thomas and others (Ida, Gaspra) and Gaskell (Eros).
- To my knowledge this is the first test of the wobble against the shapes of thousands of asteroids, and against Ida, Gaspra and Eros. I found no earlier report of eclipses in either asteroid, and neither is on Johnston's list of asteroids with satellites (22 December 2026). I can't rule out one that I missed.

## What is not proven

- That the two parts are separate. A dense light curve in the next edge-on season could settle it, or a star passing behind.
- The bodies are modelled as smooth egg shapes of the same material. Real ones are lumpy.
- Most of the 43 are probably single lopsided bodies. Several pass only just: a separate program got 41, of which 35 are the same.
- The spin wins against all other rates only if the axis of the shape model is taken as given.
- The wobble says where the light is, not where the mass is.

## What went wrong on the way

- My rule for the ZTF test was too weak. 300 invented single bodies out of 300 pass it too, with strengths of 0.60 to 0.93. Only the size of the effect says something: 0 and 1 of the 300 reach the real value. The fair test above replaces it.
- The checking program also made a mistake. It first said that no single body can copy the light, because its search stopped too early. It found and corrected that itself. Until then I believed (16941) was proven to be two separate bodies.
- I read the longitudes of Gaspra's shape in the wrong direction and tested its mirror image. The result was wrong (-0.45) and is in the log. The file says clearly which way they run.
- My first rule for finding dips missed Brendelia, a known double, because its period is rounded and the dips come a little early. Since then every curve is also looked at.
- My first two-body fit of Brendelia started from bodies much too close together and did not fit. It was done again.
- My first period from the dips lost count of the turns across a gap in the data. Done again.
- My first ranges for sizes and distances were much too narrow.
- I first wrote that positions can tell which of two possible axes is right. For Arecibo they do, clearly. In general the separate program found 14 of 18 right when the difference is large, and 43 of 75 overall. That is not a method.

## How to check it

Both can be caught from the ground in a season when they are edge-on: **(6916) from August 2027 to February 2028, at best magnitude 17.1 in November 2027**, and (16941) from March to May 2029, at best 16.9. The dips last about 2 to 3 hours and come twice per turn. Dates for the others are in [when_to_look.csv](when_to_look.csv).

Files: [curves over one turn](eclipse_curves.csv), [ZTF points](ztf_points.csv), [code](code), [every step with its time](rules_and_log.md). Data: Gaia DR4, DAMIT, TESS full-frame images (MAST), ZTF through Fink, NASA PDS, JPL Horizons.
