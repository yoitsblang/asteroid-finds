# Sunlight steers asteroids: an independent check, and why round ones seem to resist

Sunlight warms a spinning asteroid. The warm side turns away and gives the heat off again, which pushes the asteroid a little (the Yarkovsky effect). An asteroid that spins forward should drift outward, one that spins backward inward. This was measured for small asteroids near Earth. In the main belt it is so weak that nobody could see it in single asteroids.

On 21 December 2026 [M. M. Bayraktar](https://zenodo.org/records/25572599) reported it for main-belt asteroids as a group, for the first time. My programs and rules for the same test were finished before I read that report. So this is an independent check of it, not a first.

## 1. The push is there

![Drift against spin direction, and the shape question](spin_push.png)

16,773 main-belt asteroids with a known spin direction, positions from the Gaia satellite (Data Release 4) and from ground telescopes since 1993:

| Test | Push for an asteroid of 1 km, 0.0001 AU per million years |
|---|---|
| **Gaia and ground telescopes** | **+1.45 +- 0.18 (8 errors)** |
| Ground data before July 2014 only, with Gaia | +1.60 +- 0.29 |
| Ground data after July 2014 only, with Gaia | +1.37 +- 0.26 |
| Gaia alone | +1.42 +- 0.79 |
| With spin directions from Gaia DR4 instead (17,764 asteroids) | +1.37 +- 0.18 |
| Asteroids in a family / in no family | +1.57 +- 0.30 / +1.41 +- 0.23 |
| Control: spin directions shuffled | 0.0 +- 0.2 |
| Control: the two sideways parts of the spin axis | +1.0 +- 0.6 / -0.4 +- 0.6 |
| Control: push out of the orbit plane | +0.5 +- 2.2 |

That is a change of about 22 metres a year in the size of the orbit for an asteroid of 1 km, and 6 metres a year for one of 3.5 km.

Bayraktar found 0.40 +- 0.05 of the push expected from asteroid Bennu when he used measured sizes, and 0.44 +- 0.05 with the DAMIT spin directions. In the same unit mine is about 0.45 +- 0.06. The two agree.

**Is it a real push or a shift between Gaia and the ground?** A real push grows with the square of the time. A constant shift between the two data sets would look 3 times stronger in the new data than in the old. It does not: a push alone fits better than a shift alone by 34 in chi square, and with both allowed the shift is +0.05 +- 0.13 thousandths of an arcsecond.

**Do my programs measure a push correctly?** 17 near-Earth asteroids whose push is known from JPL went through the same programs. Difference in units of the error: mean +0.36, scatter 1.21. The one clear miss is (3200) Phaethon (3.9 errors), which goes closer to the Sun than anything in this test.

## 2. Why round asteroids seem to resist

Bayraktar found the push strong in long asteroids and weak in round ones, and left the cause open. I see the same. A large part of the answer seems to be simple: **for round asteroids the listed spin direction is often wrong**, because a round body hardly changes its brightness as it turns.

Two checks that use no motion data at all:

| Shape in Gaia DR4 (short axis / long axis) | Push found | Spin side fits the side in the family | Spin side agrees with separate models |
|---|---|---|---|
| under 0.55 (long) | 2.24 +- 0.29 | +0.50 +- 0.02 | 94.8% |
| 0.55 to 0.70 | 1.44 +- 0.34 | +0.52 +- 0.02 | 94.8% |
| 0.70 to 0.85 | 0.78 +- 0.38 | +0.38 +- 0.02 | 88.8% |
| over 0.85 (round) | 0.48 +- 0.48 | +0.21 +- 0.03 | 78.4% |

- *Side in the family:* forward spinners should sit on the outer side of their family, backward ones on the inner side. +1 would be perfect order, 0 none. 9,492 members.
- *Separate models:* spin directions worked out by other groups with fuller shape models, 8,133 asteroids. Many of these use earlier Gaia data as well, so the true error share may be higher.

If the push is weakened in step with the family column, the four values fit (chi square 6.2 for 3, probability 0.10). One push for all shapes does not fit (14.7 for 3, probability 0.002). This does not prove that wrong directions are the whole story. A real difference between shapes may remain.

**Added in the evening: the number of brightness points matters as much as the shape.** For each family I took the share of forward spinners on the outer side minus the share on the inner side. 1 would be perfect order, 0 none, and a lopsided family can't fake it. No motion data is used.

| Brightness points in Gaia DR4 | Place 0.3 to 0.6 of the way to the family's edge | Place 0.6 to 1 |
|---|---|---|
| under 30 | 0.28 +- 0.05 | 0.35 +- 0.08 |
| 30 to 40 | 0.40 +- 0.04 | 0.55 +- 0.05 |
| 40 to 50 | 0.45 +- 0.04 | 0.55 +- 0.06 |
| 50 to 65 | 0.55 +- 0.04 | 0.56 +- 0.05 |
| over 65 | 0.54 +- 0.05 | 0.66 +- 0.06 |

The place in a family has nothing to do with how often Gaia looked. So the order should be the same in every line, and it isn't. If all directions in the last line were right, about 1 in 4 of those with under 30 points would be wrong. For round ones (over 0.85) with under 40 points no order can be seen at all (-0.18 +- 0.15).

What to do with it: a study that uses the Gaia DR4 spin directions should treat those with an axis ratio over 0.85 (13% of the list) or with fewer than 30 to 40 brightness points with care. The Gaia team itself warns that nearly round bodies are hard to solve.

## Limits

- The push is seen in the group, not in any single asteroid.
- Sizes are partly estimated from brightness.
- The spin directions come mostly from Gaia brightness data, so the two tables of directions are not independent of each other.
- The average drift of all asteroids together is not meaningful here, only the difference between forward and backward spinners.

Rules written before each test, with every step, change and mistake: [rules_and_log.md](rules_and_log.md). Code: [code](code), with the paths of my computer.

Data: ESA Gaia DR4, Minor Planet Center, JPL Horizons and star catalogue corrections (Eggl et al. 2020), SsODNet, DAMIT, Nesvorny families (2015).

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
