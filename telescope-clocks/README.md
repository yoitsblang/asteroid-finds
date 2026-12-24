# ZTF asteroid positions before 2021 carry the wrong time, by about 15 seconds

Every measured position of an asteroid needs a time. If the time is wrong, the asteroid seems to sit ahead of or behind its real place, and the more so the faster it moves. I used that to read the clocks of the telescopes from the asteroids themselves: 23.2 million nights of measurements, 211 stations, 1993 to 2026.

**The main result: all positions I measured from ZTF (Palomar, station code I41) between December 2017 and December 2020 are stamped about 15 seconds too early. The time given is the start of the exposure, not the middle.** From January 2021 on it is the middle, as it should be. The old records are still in the Minor Planet Center's archive, and I found no mark on them that says so.

![Clock error by month for three telescopes](telescope_clocks.png)

*Blue: measured from ordinary slow asteroids, month by month. Orange: a separate check with asteroids near Earth against NASA's orbits. Grey: a telescope with a good clock, for comparison.*

## Four separate signs for ZTF
1. **Slow asteroids.** All 35 months I could measure up to December 2020 give between -14.8 and -17.7 seconds. All 19 months I could measure in 2021 and 2022 give between -0.4 and -1.4. The step in between is 15 seconds, half of ZTF's usual 30 second exposure. East-west and north-south motion give the same number, though they have nothing to do with each other.
2. **The day it changed.** Night by night, the change falls between 21 and 31 December 2020.
3. **Asteroids near Earth against NASA's orbits.** I wrote the prediction down first (-16 seconds before, -1 after). Result: -15.5 +- 0.3 seconds before (18 nights, 16 asteroids) and -0.7 +- 1.0 after (9 nights). On average they were 0.96 arcseconds off along their path and 0.00 across it, which is what a wrong time does. Six other big telescopes came out between -0.5 and +0.2 seconds in the same test.
4. **ZTF's own image log, all of it.** I compared 820,085 reported times of 10,989 asteroids with the start of all 809,389 exposures in ZTF's public log.

| Reported times | Number | Compared with ZTF's log |
|---|---|---|
| January 2018 to 21 December 2020 | 466,299 | 99.9% within 2 seconds of the **start** of an exposure, middle value 0.00 seconds after it |
| 31 December 2020 to 2022 | 353,786 | 100.0% within 2 seconds of the **middle**, middle value 15.00 seconds after the start |

   On every night I looked at from 14 to 21 December 2020, all times are starts. On every night from 31 December 2020 to 6 January 2021, all are middles.

**Why it happened, most likely.** [ZTF's own manual](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_explanatory_supplement.pdf) (June 2020, page 96) warns that the times written in its picture files are the start of the exposure and not the middle. It says nothing about the positions sent to the Minor Planet Center. The times there are the same start times.

The fastest asteroids (over 0.2 arcseconds a second) seem to have had the right time all along (four nights before the change, +0.9 +- 0.3 seconds). ZTF finds those with a separate program for streaks. That may be why nobody seems to have written about it. The exposure log confirms it for the asteroids on NASA's impact risk list: the streak program reports both ends of a trail, one with the start time and one with the end time, and both are right (275 pairs).

**Does it matter for the impact risk list? Hardly.** 118 of the 2,282 objects on [JPL's Sentry list](https://cneos.jpl.nasa.gov/sentry/) have ZTF positions from before 2021, 782 in all. Only 23 positions of 9 objects carry the start time alone. Ten of them belong to (29075) 1950 DA, the first on the list, whose orbit also rests on radar and hundreds of other positions. The other eight: 2018 GE2, 2018 NW, 2018 WS, 2019 KL, 2020 OB, 2020 TD7, 2020 WN5, 2020 XF4. I did not compute their orbits again.

**How big it is.** In my sample: 2.0 million positions of 33,268 asteroids. The usual shift is 0.14 arcseconds, for one in ten more than 0.25. For an asteroid passing close to Earth it can be 1 to 3 arcseconds.

**The cure.** For I41 before 22 December 2020: add half the exposure time, which is 15 seconds for nearly all pictures. Not for the streaks.

## Two that are recent
- **Space Surveillance Telescope, Australia (P07): about 2 to 3 seconds early, every year from 2020 to 2026, and still so in 2026.** 55 of 56 months are below zero. Asteroids near Earth against NASA's orbits: -1.9 +- 0.4 seconds (46 nights, 26 asteroids). I don't know the cause.
- **Xinglong, China (327): -8 seconds in November 2025, -21 in December 2025, -3 in January 2026**, then about right. The one near-Earth night in that time gives -10 seconds, seven later nights between -1.4 and +1.0.

## All stations that were clearly off by more than a second in some year
I41 in 2013 is the older camera at the same telescope (PTF). The rule was fixed before the run: at least 1 second and 8 errors from zero, and the same from east-west and north-south motion and from even and odd numbered asteroids. 69 years at 40 stations pass it, with 2.75 million of the 23.2 million nights. Minus means the time is too early.

| Code | Station | Years | Clock error, seconds | Nights in those years |
|---|---|---|---|---|
| 704 | Lincoln Laboratory ETS, New Mexico | 2000, 2002, 2003, 2005, 2007, 2010 | -2.7 to -1.1 | 990,165 |
| I41 | Palomar Mountain--ZTF | 2013, 2017 to 2020 | -16.9 to -1.8 | 721,620 |
| P07 | Space Surveillance Telescope, HEH Station | 2022 to 2026 | -3.4 to -1.6 | 385,954 |
| 699 | Lowell Observatory-LONEOS | 1998, 1999, 2006 | +1.6 to +38.5 | 95,220 |
| 703 | University of Arizona Catalina Sky Survey | 2003, 2008 | -7.5 to +3.2 | 91,966 |
| 644 | Palomar Mountain/NEAT | 2001, 2006 | -2.9 to -1.4 | 89,761 |
| F51 | Pan-STARRS 1, Haleakala | 2012 | -1.1 | 82,848 |
| G96 | University of Arizona Mt. Lemmon Survey | 2007, 2011 | -2.5 to -2.0 | 78,302 |
| 327 | Peking Observatory, Xinglong Station | 2025, 2026 | -9.5 to -1.3 | 49,328 |
| 691 | Steward Observatory, Kitt Peak-Spacewatch | 2003, 2006 | -3.4 to -2.4 | 41,034 |
| W92 | MASTER-OAFA Observatory, San Juan | 2017, 2021 | +5.3 to +10.5 | 22,060 |
| H15 | ISON-NM Observatory, Mayhill | 2016 | +4.0 | 13,148 |
| 926 | Tenagra II Observatory, Nogales | 2013 | +2.7 | 12,386 |
| J43 | Oukaimeden Observatory, Marrakech | 2016 | +4.7 | 11,873 |
| K95 | MASTER-SAAO Observatory, Sutherland | 2021 | -5.6 | 9,560 |
| D29 | Purple Mountain Observatory, XuYi Station | 2009 | +6.3 | 8,886 |
| C41 | MASTER-II Observatory, Kislovodsk | 2012, 2013 | -72.8 to -18.0 | 8,859 |
| V00 | Kitt Peak-Bok | 2022 | -1.3 | 7,279 |
| 705 | Apache Point | 2005, 2006 | +32.3 to +32.9 | 3,947 |
| D54 | MASTER-II Observatory, Blagoveshchensk | 2013, 2014 | -29.1 to -14.0 | 3,381 |
| I02 | Cerro Tololo Observatory, La Serena--2MASS | 1999, 2000 | -12.2 to -11.6 | 3,024 |
| 910 | Caussols-ODAS | 1997, 1998 | +117.9 to +119.3 | 2,625 |
| N56 | Jiama'erdeng Tianwentai JIST project, Ali, Tibet | 2021 | -14.4 | 2,146 |
| C94 | MASTER-II Observatory, Tunka | 2012, 2013 | -86.2 to -36.8 | 1,665 |
| O17 | Purple Mountain Observatory, Lenghu-1 | 2022 | +68.9 | 1,643 |
| A14 | Les Engarouines Observatory | 2011 | -6.9 | 1,614 |
| 120 | Visnjan | 2000 | -20.1 | 1,413 |
| G91 | Whipple Observatory, Mt. Hopkins--2MASS | 1998, 1999 | -13.4 to -9.3 | 1,308 |
| N86 | Xingming Observatory-KATS, Nanshan | 2021 | -31.2 | 1,022 |
| 599 | Campo Imperatore-CINEOS | 2005 | +5.4 | 969 |
| 673 | Table Mountain Observatory, Wrightwood | 2015, 2017 | +1.4 to +24.4 | 866 |
| W84 | Cerro Tololo-DECam | 2019 | -1.7 | 778 |
| A50 | Andrushivka Astronomical Observatory | 2012 | +36.7 | 760 |
| Q62 | iTelescope Observatory, Siding Spring | 2015 | -119.3 | 598 |
| Z32 | Observatorio Astrofisico de Javalambre, Arcos de las Salinas | 2017 | -23.3 | 449 |
| 049 | Uppsala-Kvistaberg | 2000 | +104.3 | 393 |
| H68 | Red Barn Observatory, Ty Ty | 2007 | -14.0 | 316 |
| 118 | Astronomical and Geophysical Observatory, Modra | 2017 | -85.3 | 250 |
| V42 | Dimension Point, Mayhill | 2025 | +49.5 | 216 |
| M52 | Sassari | 2023 | -53.6 | 196 |

Every station and year, also the good ones: [clocks_by_year.csv](clocks_by_year.csv). By month for the figure: [by_month.csv](by_month.csv).

## What this does not show
- **Errors under 1 second.** Of the 184 station years measured to better than 0.15 seconds, 137 lie within 1 second of zero. But good telescopes swing by up to 0.9 seconds from one half year to the next in this method, so small numbers mean nothing here.
- **The cause**, except for ZTF. A wrong time can come from the clock, from the start of the exposure given for the middle, or from the software. Some stations may have been right for part of a bad year.
- **Small stations** in the table rest on a few hundred nights. Several values near a whole or half minute may be exposure times or typing slips.
- Some of this was known. That the Sloan survey (705) has a time problem in the archive [was noted before](https://arxiv.org/pdf/2502.13222), and the asteroid warning network [tested many stations' clocks](https://iopscience.iop.org/article/10.3847/PSJ/acfd22) in 2019 and 2021. I found no earlier report of the ZTF, P07 or Xinglong errors. ZTF's team clearly fixed it at the end of 2020, so they must have seen it.

## Does it touch my other results?
The [drift across the Hungaria family](../hungaria-spreading/README.md) (its cause is open, see there): no. With 349 station years of clock errors taken out the slope is 56.2 +- 3.5 instead of 56.9 +- 3.6. Without any ZTF position it is 56.2 +- 3.6. The [asteroid masses](../asteroid-masses/README.md): no. All 11,018 small asteroids were run again without the bad positions. Of 201 masses known better than 5 errors, none moved by more than 0.21 of its error (median 0.05). Ceres and Vesta did not change in the first five digits.

## How it was done
Orbits of 34,120 asteroids from the Gaia satellite, carried to other years with all planets and the heavy asteroids pulling. For every station, year and star catalogue: difference between measured and expected place = a constant, minus clock error times the asteroid's own speed at that moment, plus a term for the air. Star catalogue errors were corrected first with [JPL's tables](https://arxiv.org/abs/1909.04558). Code in [code](code), with the paths of my computer. Log with all numbers: [rules_and_log.md](rules_and_log.md).

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
