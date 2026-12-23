# ATLAS measures asteroids against stars where they stood in 2015

ATLAS is the network of telescopes that watches the whole sky every night for asteroids on their way to Earth. To say where an asteroid is, it compares it with stars from a catalogue. The stars move a little every year. The positions ATLAS reports are off by just the amount the stars have moved since mid 2015, the date of the catalogue. The error grows every year and was still there in December 2026.

![Left: the error follows the motion of the stars. Right: it grows by one year each year.](chart.png)

*Left: average error in each part of the sky against the average motion of the stars there. The dashed line is a prediction, not a fit. For Pan-STARRS and Rubin a constant offset was taken out, for ATLAS nothing. Right: how old the star positions are, by year.*

## How big it is

| | Before | After the correction |
|---|---|---|
| Average error to the north, 2025 and 2026 | +62 to +70 mas | -3 to +4 mas |
| Typical error of one asteroid, averaged over a year or two of nights | 93 to 100 mas | 30 to 51 mas |

1 mas is a thousandth of an arcsecond. The correction has no fitted number in it: only Gaia's star motions and the date 2015.5. One single ATLAS measurement scatters by about 150 mas, so the error is hard to see in one night. It does not average out over many nights, because it always points the same way in the same part of the sky.

## Why I believe it

1. **Written down first.** The prediction (slope 1 in both directions, 0 for Rubin) was in the log before the test.
2. **It grows by one year each year.** T05: 0.97 +- 0.04 a year from 2018 to 2026, starting from 2015.2. T08: 0.92 +- 0.04, starting from 2014.9.
3. **Direct comparison with Rubin.** 800 asteroids seen by both on the same nights in 2025, no orbit needed: the stars of ATLAS are 10.0 +- 0.2 years old. The date 2015.5 predicts 10.05.
4. **JPL's orbits say the same.** With positions from JPL Horizons in place of my orbits: 10.4 +- 0.7 years for T05 (10.5 expected) and 11.1 +- 0.6 for W68 (10.2 expected). Rubin: 0.4 +- 0.3.
5. **The method finds known cases.** Pan-STARRS shows the same fault while it used the first Gaia catalogue, which has no motions for most stars, and it goes away when they switched to Gaia 3 in 2023. An old catalogue from about 1999 (2MASS) comes out 11 to 14 years behind for Pan-STARRS in 2015 to 2017, where 16 to 18 are expected: right in kind, somewhat small.
6. **It is still there.** Pictures from October to mid December 2026 alone, all five telescopes: 11.3 +- 0.4 years, with 11.3 expected.
7. **The wrong use of the correction fails.** Applied to Rubin, which does not need it, it makes the positions ten times worse.

## All telescopes

| Telescope | Codes | Star positions behind in 2025 |
|---|---|---|
| ATLAS Hawaii | T05, T08 | 10.4 +- 0.2, 10.4 +- 0.3 years |
| ATLAS South Africa, Chile | M22, W68 | 10.3 +- 0.2, 11.0 +- 0.2 years |
| ATLAS Tenerife | R17 | 9.6 +- 0.2 years |
| Space Surveillance Telescope, Australia | P07 | 22.0 +- 0.7 years |
| ZTF (reports the first Gaia catalogue) | I41 | 10.4 +- 1.1 years |
| Catalina | G96 | 1.9 +- 0.4 years |
| Pan-STARRS | F51, F52 | 0.2 +- 0.1, 1.1 +- 0.2 years |
| Rubin | X05 | -0.2 +- 0.1 years |

The Space Surveillance Telescope has the same fault with an older date: 19.3 +- 1.1 years in 2020, 20.3 +- 0.3 in 2021, 22.2 +- 0.5 in 2022, 26.8 +- 0.8 in 2026. That fits stars left where they stood in the year 2000. At its former place in New Mexico (G45) it was 17.8 +- 0.4 years in 2016. It names the catalogue Gaia 2 as well.

Every telescope and year: [all_telescopes_by_year.txt](all_telescopes_by_year.txt). The errors come from resampling the asteroids and do not contain the choice of the stars (see below).

## How to use it

[fix_atlas.py](fix_atlas.py) corrects a position of T05, T08, M22, W68 or R17 that names the catalogue "Gaia2". It reads [star_motion_map.csv](star_motion_map.csv), the average motion of ordinary stars in 3,072 patches of the sky.

```
python fix_atlas.py RA DEC JD
```

The better cure is at the source: move each star to the date of the picture before it is used. The catalogue has the motions.

## What is not known

- I have not seen the software of ATLAS. That the motions are left out is concluded from the positions.
- The stars ATLAS uses are not known to me. I took Gaia stars of magnitude 14 to 18. A map of brighter or fewer stars changes the size (with too few stars it falls to half, because noise in the map dilutes it), but not the growth with time or the agreement between telescopes.
- T05 and T08 follow the straight line only roughly: chi square 15 for 7 and for 6 numbers.
- The sample is 2,000 numbered asteroids that Gaia measured well. ATLAS made 64% of their reported positions in 2025 and 2026. For fainter asteroids its share is smaller.
- What it does to the orbits of dangerous asteroids was not tested. Orbit programs give ATLAS measurements a low weight, so the effect on most of them should be small.
- Pan-STARRS has another error that I cannot explain: 10 to 40 mas to the north, in every year.
- The same mistake with an older catalogue was described for Pan-STARRS in 2012 ([Icarus note](https://www.sciencedirect.com/science/article/abs/pii/S0019103512004964)). I found no earlier report of it for ATLAS or for the Gaia catalogues. The usual correction for catalogue errors ([Eggl and others 2020](https://arxiv.org/abs/1909.04558)) does nothing for positions marked "Gaia2".

## How it was done

Orbits of 2,000 asteroids from the Gaia satellite alone (Gaia DR4, 2014 to 2020), carried forward to 2026 with all planets and 1,005 asteroids pulling. Then every reported position of 13 telescopes at the Minor Planet Center was compared with them. Rubin's positions agree with these orbits to a few mas. Code in [code](code), with the paths of my computer. Log with all numbers: [rules_and_log.md](rules_and_log.md).

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
