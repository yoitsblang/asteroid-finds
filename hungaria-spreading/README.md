# A drift that grows across the Hungaria asteroid family: spreading, or a false trend?

> **Correction, 23 December 2026, 22:02. The first version of this page said the family is "seen spreading" and gave its age. That is not proven, and the age is withdrawn for now.** The numbers below are right and repeatable, but two tests say the cause may be something else:
>
> 1. **Asteroids outside the family do nearly the same.** I had compared family members of limited distance for their size with outsiders of every size. With the same limit for both, the outsiders give 44 +- 12 (171 asteroids) and the family 57 +- 4. The first version said 17 +- 11.
> 2. **The drift follows the place, not the spin.** Sunlight pushes forward spinners outward and backward spinners inward. In the inner half the forward spinners move inward just as fast as the backward ones (-2.4 +- 0.4 and -2.5 +- 0.3, in 0.0001 AU per million years; 851 members with a spin from Gaia). Either about a quarter of those spin directions are wrong, or a false trend with distance from the Sun is in the data. I had run a form of this test at 18:08, before the first version went up, and did not report it. I should have.
>
> What speaks against a false trend: large asteroids of the zone show none (6 +- 15 in the family), and nine groups of telescopes agree. So it is open. I am looking for the cause, and the answer will stand here either way. **Please do not quote the age.**

*The text below is the first version, for the record.*

## First version: "An asteroid family seen spreading apart, and its age read from the speed"


Long ago something smashed an asteroid near the inner edge of the asteroid belt. Thousands of pieces are left: the Hungaria family. Sunlight has been pushing the pieces ever since, some inward and some outward, by a few metres to a few tens of metres a year. That is the accepted reason why such families are spread out. The speeds of the pieces themselves had not been measured across an old family, as far as I can find.

Here they are. The farther a piece sits from the middle, the faster it still moves away from it.

![Drift against distance, and the slope from nine groups of telescopes](family_spreading.png)

It works like the expanding universe: distance divided by speed gives the time since the start. No size, density or surface has to be assumed.

- **4,438 members:** slope 57.1 +- 3.7 (in 0.0001 AU per AU per million years), 15.6 times its error.
- **Age: about 175 million years** (+- 11 from the measurement alone). With everything below that could shift it: between about 135 and 250.
- Ages worked out before from the shape of the family and a theoretical push: [208 +- 65 and 205 +- 62](https://arxiv.org/pdf/1504.05461) (Spoto and others 2015), 274 (Milani and others 2010), [about 500](https://boulder.swri.edu/~bottke/Reprints/Warner_2009_Hungaria_Review_Final.pdf) (Warner and others 2009). The newest one, from the family's shape and how often its spins change, is [220, between 170 and 330](https://iopscience.iop.org/article/10.3847/PSJ/ae6501) (Dermott, Christou and Li, May 2026). This measurement agrees with all but the last of the older ones. An age of 500 would need a slope of 20 instead of 57.

## How

Gaia (Data Release 4) measured these asteroids from 2014 to 2020 to about a thousandth of an arcsecond. I fitted an orbit to that and compared it with every position telescopes on the ground have reported since 1993. A push of 30 metres a year adds up to tens of kilometres along the path. For one asteroid that is lost in the noise. For thousands it is not.

## How I tried to break it

| Test | Result |
|---|---|
| **A second sample**, measured only after the rules and borders were written down: 2,211 new members | 57.2 +- 5.2 (first sample 58.2 +- 5.1) |
| Nine groups of telescopes, each alone with Gaia | 25 to 66, one value fits all (chi2 6.5 for 8); average 49.6 +- 3.0 |
| Positions before July 2014 only, after only | 52.8 +- 5.7, 57.6 +- 4.9 |
| Gaia alone | 35.5 +- 20.6 (too weak to say much) |
| Sizes under 0.8 km, 0.8 to 1.1, 1.1 to 1.5, over 1.5 km | 52 +- 6, 65 +- 6, 47 +- 10, 64 +- 14: the same, as a steady spread asks |
| 226 asteroids of the same zone outside the family | 16.8 +- 10.7 |
| Distances shuffled 5,000 times | largest 12.6 |
| Pushes in the other two directions (towards the Sun, out of the plane) | -0.5 and +0.4 errors |
| Tilt and shape of the orbit in place of distance | 0.0 and 0.5 errors, with distance in the fit |
| My orbit program against NASA's (JPL Horizons), 9 asteroids, 1993 to 2025 | 1 to 24 km apart, no common push |
| Same slope measured in windows all over the belt | typically 10, largest 20 |

**Telescope clocks (added 23 December, evening).** Some telescopes reported wrong times, ZTF by [15 seconds until the end of 2020](../telescope-clocks/README.md). With 349 station years of clock errors taken out the slope is 56.2 +- 3.5 (15.9 errors), before that 56.9 +- 3.6 with the same 4,694 members. Without any ZTF position: 56.2 +- 3.6. The clocks did not make this result.

## What is not settled

- **A false slope of 10 to 17 is possible.** The asteroids outside the family are few and give 16.8 +- 10.7. My written rule was to take that off: then the age is 248 +- 87 million years, and 500 is only 1.8 errors away.
- **The middle is off.** The drift is zero at 1.958 AU, not at 1.944 AU where (434) Hungaria sits. Either more pieces drift inward than outward, or a small common error is left in the Gaia positions. It shifts the line, not its slope.
- **The clock assumes each piece always drifted as it does now.** In a simulation with spins that change, a spread-out start and spins that creep upright, the true age comes out 22% lower to 14% higher than distance over speed. With the spin times of Dermott and others (70 to 220 million years) 175 becomes 134 to 157.
- Other families: 38,000 members of all other large families together point the same way (over 6 errors), but only 2 to 3 errors once a smooth false drift with distance is allowed. That is a hint, not a finding. No single other family is clear yet.

## Who did what before

The idea that sunlight spreads families is from the 1990s and 2000s. For two young families (Karin, about 6 million years, [Nesvorny and Bottke 2004](https://www2.boulder.swri.edu/~bottke/Reprints/Nesvorny_Bottke_2004_Icarus_170_324_Direct_Detection_Yark_Main_Belt_Asteroids.pdf), and [Veritas](https://arxiv.org/pdf/1705.04333), about 8) average drifts were worked out by winding the orbits back. [M. M. Bayraktar](https://zenodo.org/records/25572599) (December 2026) measured the push with Gaia DR4 for asteroids of known spin. That paper also compared the inner and outer sides of families (2.7 errors) and did not claim to have seen them spread. I also saw the push with spins ([here](../asteroid-push/README.md)), after that paper.

Drift of every asteroid used: [drifts.csv](drifts.csv). Rules and full log, with the times: [rules_and_log.md](rules_and_log.md). Code: [code](code), with the paths of my computer. Family list and orbits: Nesvorny and others, NASA Planetary Data System.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
