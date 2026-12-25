# Seven unclaimed sightings matched to near-Earth asteroids

The Minor Planet Center keeps a public file of sightings that nobody could match to an asteroid: two or more positions of one moving dot in one night, 8.8 million positions in all. If one of them belongs to a near-Earth asteroid with a short record, its orbit gets better without a new picture.

I carried the orbits of 33,817 near-Earth asteroids (JPL) through a window around their known dates with my own program and compared them with that whole file. Seven sightings were good enough to send to the Minor Planet Center as identifications, on 24 December 2026: **four fit cleanly, three fit less well** (see below). The receipt is confirmed; whether they accept them is not known yet.

| Asteroid | Sighting | Station | Its label | Outside the known dates by | Miss (arcsec) | Expected error (arcsec) | Misfit (1 = as expected) | Orbit size known better, times |
|---|---|---|---|---|---|---|---|---|
| 2015 FL35 | 2015-03-25 | G48 | F00824 | 1.6 days after | 0.6 | 7.7 by 0.64 | 0.3 | 1.1 |
| 2015 NG13 | 2015-06-24 | Y00 | S506809 | 11 days before | 3.9 | 19.9 by 1.00 | 0.7 | 1.2 |
| 2019 QS1 | 2019-11-01 | T09 | H492734 | 33 days after | 0.3 | 0.1 by 0.04 | 0.7 | 1.2 |
| 2026 LG | 2026-05-30 | M22 | A11D0Xd | 6.1 days before | 20.2 | 26.0 by 1.08 | 1.2 | 1.0 |
| 2015 TB | 2015-10-20 | T09 | H471194 | 3.2 days after | 0.3 | 0.4 by 0.26 | 4.0 | 1.0 |
| 2019 SR5 | 2019-11-01 | T09 | H460981 | 13 days after | 6.2 | 3.6 by 0.31 | 4.9 | 7.2 |
| 2022 UY3 | 2019-11-02 | T09 | H242570 | 3.0 years before | 18.2 | 12.5 by 0.15 | 5.0 | 1.1 |

*Miss* is how far the sighting lies from the place that the orbit gives **without** it. *Expected error* is the long and short half-axis of the error ellipse of that orbit; it leaves out the error of the sighting itself. *Misfit* puts both together: about 1 when all errors are as assumed. In my test with known asteroids it was mostly under 1 and never over 4.2.

## Why these seven

- **Four are clean:** 2015 FL35, 2015 NG13, 2019 QS1 and 2026 LG. One orbit runs through the published positions and the sighting, and the published ones fit as well as before.
- **Three are likely, not certain:** 2015 TB, 2019 SR5 and 2022 UY3 have a misfit of 4 to 5. For 2019 SR5 the published positions also fit worse once the sighting is added (0.81 becomes 1.36). A small error in the time or in the star positions of that night would do this, and so would a wrong match.
- **Not luck.** The same search on six copies of the file, shifted along the sky by 3, 6 and 9 degrees both ways, gave 1 match of this quality in all six together. The true sky gave 14.
- **The method finds what is there.** For 40 random near-Earth asteroids I hid the last night: all 40 came back, and the same nights moved by one arcminute were all refused.
- Of the other seven, one was much too faint (2011 BZ11) and six were not clear enough. They were not sent.

## What it is worth

Little. The four clean ones hardly change their orbits. Only 2019 SR5 would gain a lot (about 7 times), and it is one of the three less certain ones. None of the seven is on NASA's list of possible impacts. This file is already searched well, by the Minor Planet Center itself and by Weryk, Wainscoat and Vereš (EPSC-DPS 2019). The honest main result is that near-Earth asteroids with short records have almost nothing left in it.

Data: Minor Planet Center (isolated tracklet file and observations), JPL Small-Body Database.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
