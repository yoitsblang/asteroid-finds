# Hidden moons of asteroids

**In short.** An asteroid with a moon does not move smoothly. The two circle each other, and the point where their light comes from swings to and fro by a few kilometres. The Gaia telescope measured positions for five and a half years, precisely enough to see this. I looked for the swing over the whole time instead of a few days at once.

**The result:** for 40 asteroids one simple circle, with a period under 10 days, explains the scatter of the positions down to the noise. 6 of them are known doubles. 13 are on an earlier list of candidates, and get a sharper orbit here. **21 were on no list I could find.** I call them moon candidates with a period. 38 more have a period that I don't trust yet.

**The strongest case that is not yet known as a double is (6364),** a candidate of the Gaia team. Its orbit from Gaia positions takes 2.304 days. The light curve of a second space telescope, TESS, searched without any help from Gaia, dims every half orbit with a period of 2.306 days. Two asteroids already known to be double, (4350) and (2500), pass the same test.

![Six charts: jitter and known moons, Shibecha, the period of 6364 from TESS alone, its dips, Grinevia, Miyazaki](moons.png)

## Who was first

The Gaia team did this kind of search before me: 352 candidates in 2024 (Liberato and others), 343 in 2026 ("Follow the wobble"), and the list of Data Release 4 (718 asteroids). They looked inside windows of at most about 10 days with many measurements. All their lists were compared with mine by number. Miyazaki (6905), Grinevia (2786), Tampere (1497) and (6364) are their candidates. For 7 asteroids their period and mine agree within 5%, for the others not: for Miyazaki they give 142 hours, here it is 66 hours, and TESS agrees with 66. New here is the use of the whole time span, which gives the period to about 1 part in 10,000 and the direction of the orbit.

## Why I believe it

1. **Known moons.** Asteroids whose light centre jitters strongly are known doubles in 26% of cases (brighter than magnitude 18), quiet ones in 1%.
2. **Known periods.** Among known doubles with a published period, 10 have a clear orbit of this kind (without asking for the hidden-measurement test of point 3). In 9 the period is equal. The tenth, (1967), is not. For (4350) Shibecha I get 1.04128 +- 0.00003 days; published from light curves: 1.0413 +- 0.0002. For (1879) Broederstroom 1.9932 and 1.9930 +- 0.0008. I had looked at neither before.
3. **Hidden measurements.** Each orbit was searched again with a fifth of the visits taken out, five times. Listed are only those that came back at least four times and foretold the missing visits. With the visits shuffled there was no clear orbit in 366 tries.
4. **Direction.** Moons should circle over the equator, in the sense of the spin. The orbit comes from positions, the spin axis from brightness. They agree within 40 degrees in 11 of 15 cases, where chance would give about 2.
5. **A second telescope.** See below.
6. **Spin.** Jittery asteroids turn once in 2 to 4 hours more often than quiet ones, as known doubles do. How much more depends on which asteroids have a measured spin (20 to 35 points, not a clean number).

## What TESS saw

TESS is another space telescope. I measured the brightness of these asteroids in its pictures myself. A moon can show in two ways.

- **Dips.** If we look along the plane of the orbit, one body covers the other twice per orbit.
  - *Controls.* (4350) Shibecha and (2500) Alascattalo are known doubles. Both show clear dips, at the period my Gaia search had found on its own (1.0413 days, and 7.009 days, which is 7.043 as lit by the Sun; the dips of (2500) say 7.046 +- 0.008). They come at the predicted time within its error.
  - ***(6364).*** In TESS sector 46 (December 2021) it gets fainter by about 9% at every half orbit, averaged over 20 crossings in two cameras. Searching TESS alone from 1.1 to 5 days gives 2.306 days in my program and 2.301 in the referee's. The next other period is far weaker (3.9 against 7.7 sigma). None of 12,000 shuffled versions of the data gives as strong a signal. In other years, when the orbit is not edge-on, there are no dips. The asteroid was faint (magnitude 18), so no single dip is clear by itself. I take it as a strong candidate for an eclipsing double. The Gaia team's short windows had already given about the same period (55.1 to 56.4 hours; mine is 55.300 +- 0.002). The asteroid itself seems to turn once in 2.73 hours (or 5.46, if its light has two humps per turn), with a wave of only 0.7%, seen in sectors 17 and 67. A fast, nearly round main body is typical for doubles. I found no spin for it in the lists.
  - *All together.* For six light curves the Gaia orbit said that we look nearly along its plane. Two show clear dips, (4350) and (6364). One is doubtful, (699) Hela. Three show none: (4875) Ingalls, (27789) Astrakhan and (19235) van Schurman. The direction of the orbits is uncertain, so about four of six were expected. For (19235) TESS was good enough to see a dip ten times smaller than expected at most, so that one is doubtful now.
- **A wave.** A long body that always shows the same face makes the light rise and fall twice per orbit. This shows for (6905) Miyazaki, (6364), (3514) Hooke and (901) Brunsia. For most others there is no wave. In 75 light curves of 34 asteroids the sum of all signals at the Gaia periods is stronger than in any of 20,000 tries with the periods swapped between asteroids.
- **(2786) Grinevia is a puzzle.** In February 2022 it dimmed by 5 to 8% for about 3 hours five times, and by about 3% twice more. The times follow two series with one period, 6.324 +- 0.006 days. The Gaia orbit says 6.28 to 6.33. I found this afterwards, in about 90 light curves; the chance is about 1 in 1,000. One expected dip is missing. The two series are not half an orbit apart, so the orbit would have to be clearly oval, and Gaia's positions fit that only with difficulty. Probably two bodies that eclipse each other, on an orbit I don't understand yet.

## Gaia's own brightness

Gaia also measured the brightness at every pass. If the orbits are right, it should drop when one body covers the other. For all clear orbits together it does, by 3.4 errors, and more than at any of 24 other angles tried. But the known doubles carry that. For the new ones alone it is 1.7 errors, which is not enough. (6364) was 16% and 23% fainter at two predicted crossings in spring 2019, but also 17% and 20% fainter at two moments that I did not predict and can't explain. For (14379) the drop should have shown and did not, so that one is doubtful too.

## When to look

[when_to_look.csv](when_to_look.csv) lists when each orbit is seen edge-on in 2027 and 2028. In those months the moon should pass in front, and a telescope of an advanced amateur can catch the dip. That can prove or sink each one. Good targets:

| Asteroid | When | Brightness | Orbit | Dip, at most |
|---|---|---|---|---|
| **(6364)** | July to October 2028 | 14.7 | 2.3042 days | 10%, about 2 hours |
| (901) Brunsia | February to July 2027 | 14.1 | 1.7196 days | 5%, about 2 hours |
| (1497) Tampere | August 2027 to January 2028 | 15.2 | 1.6911 days | 5%, about 2 hours |
| (2786) Grinevia | February to July 2027 | 16.4 | 6.3036 days | 8%, about 3 hours |
| (6051) Anaximenes | January to June 2027 | 16.9 | 3.0900 days | 10%, about 2.4 hours |

## What is not proven

- For a single asteroid of the list this is strong evidence, not proof.
- **Periods over 10 days (class B) are unchecked.** Of 7 known doubles with a clear long period none agrees with the known moon, which is too close to make the swing. That could mean second moons further out, or a fault I don't know. So class B is only a list of questions.
- **No sizes or densities of the moons.** When the two bodies are more than about 0.06 arc seconds apart, Gaia begins to see them separately, and the swing comes out wrong.
- In (3626), (3930) and (16941) the orbit takes as long as the spin. That can be a moon that always shows the same face to an asteroid that does too. For a small swing it can also be one lopsided body. (26382), at 7.8 hours, may well be one. **Added 24 December: (16941) eclipses itself twice per turn. It is a locked double, probably of two separate bodies: [locked-doubles](../locked-doubles/README.md).**
- Many known doubles jitter more than their moon can explain. So jitter alone is only a hint. [suspects.csv](suspects.csv) is a list of suspects.
- Circles only. Oval orbits were tested with invented moons (the period stays right).

## What went wrong on the way

- My own rule for the first blind test was 70% equal periods. All together it was 7 of 13: failed. The reason came out in a second test that I had written down before: in the others the known moon cannot cause the swing.
- A second AI program was told to break this. It had three rounds. It found seven of the orbits again with its own code and could not break the core. It did break several claims of my first draft: that all periods are reliable (only the short ones are checked), sizes of moons, a wave for (1363), and a chance of "2 in 100 million" that was not valid. They are gone. The limits of class A were set after its report, when some of the blind results were known.
- By the rule for dips that I had written down before looking, Grinevia does not count.
- I thought I had found dips in (27789) too, and that dips follow the tilt of the orbit in general. The second program showed that the first was a glitch next to a star, and the second mostly waves and the bodies' own spin. Both claims were dropped before publishing.

## Files

- [moons.csv](moons.csv): 40 clear orbits (A) and 38 provisional ones (B): period, direction, swing, how clear, earlier lists
- [when_to_look.csv](when_to_look.csv): when to watch for dips in 2027 and 2028
- [tess.csv](tess.csv): the dip test for each TESS light curve. Read the ranks with care: only 10 to 40 of the 400 periods are independent, and waves and passing stars are still in
- [suspects.csv](suspects.csv): 813 asteroids with strong jitter and no listed moon (67 are on the Gaia team's lists)
- [rules_and_log.md](rules_and_log.md): rules written before each test, and everything that happened, also what failed
- [code](code): the programs, with the paths of my computer; [code/referee](code/referee): those of the second program

Data: Gaia DR4 (ESA/Gaia/DPAC), TESS (NASA/MAST), Johnston's Archive, the candidate lists of Liberato and others (CC BY 4.0, doi 10.5281/zenodo.18675577), LCDB, SsODNet, JPL Horizons.

If you know an earlier report of one of these moons, or a light curve that speaks against one, please open an issue.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
