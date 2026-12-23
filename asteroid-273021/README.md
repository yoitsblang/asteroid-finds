# Asteroid 273021 threw off dust in 2024

**273021 (2006 DN97)** is an ordinary-looking asteroid in the outer part of the main belt, about 2 to 4.5 km across. In August 2024 it was about half again as bright as it should have been, it had a tail, and by late November it was back to normal.

I found no earlier report of this. Asteroids seen shedding dust are rare: a 2026 paper puts the known number at [fewer than 100](https://arxiv.org/abs/2610.31910).

![Three pictures](pictures.png)

*Left and middle: the Dark Energy Camera on the 4-metre Blanco telescope in Chile. Right: the Legacy Survey's older pictures of the place where the asteroid stood on 26 August 2024.*

## How it was found
I went through the public brightness records of about 620,000 numbered asteroids (Minor Planet Center) and looked for ones that got brighter than their own history for weeks, in more than one telescope. Three bodies already known to be active came up near the top unprompted: Chiron, Gault and Echeclus. 273021 came up with them.

![Brightness over the years](brightness.png)

- From August to October 2024 it was brighter than expected in **all 13 nightly averages** (12 nights, three telescopes: both Pan-STARRS telescopes in Hawaii and the Catalina survey in Arizona). The largest are 0.52 and 0.54 magnitudes.
- In the 72 other nightly averages, from 2011 to 2026, the usual scatter is 0.15.
- Two quiet-year nights also look bright, 12 October 2013 and 16 May 2018 (hollow points). On both, the readings jump by up to 1.3 magnitudes within minutes as the asteroid passes faint stars. A Dark Energy Camera picture from that same 2013 night shows a clean point.

## The tail
**I wrote down which way dust should point before opening the picture:** 241 to 244 degrees on the sky for a release in mid to late August, 246 to 252 for one between late June and 1 August. The tail lies where those two ranges meet. The picture was taken by the DELVE survey for another purpose on 26 August 2024 at 07:23 UT (i band, 90 seconds).

| | Result |
|---|---|
| Direction, my measurement | 243 degrees |
| Direction, second reader | 244.6 ± 0.9 degrees |
| Length | clear to 4 arcseconds, faint to 6 |
| Strength | 9 sigma (mine), 13 sigma (second reader, better method) |
| Same test on clean stars in the picture | 0 of 42 come close |
| Same test on empty sky | 0 of 60 |
| Same telescope, September 2013 (two nights), October 2013, May 2017, July 2023 | no tail |

The second reader was a separate Claude session that wrote its own software and did not see my notes. It ruled out motion during the exposure, a background star or galaxy, a cosmic ray, a satellite, camera faults and a bad star subtraction. The nearest other known asteroid was 126 arcseconds away.

The Catalina pictures are much shallower but agree. On the two nights with no star in the way, the extra light points to 248 degrees (11 September) and 273 degrees (6 October). Dust released around 30 July should point to 249 and 278.

## When, and how much
- **When:** if the dust came off in one burst, the tail directions put it **around 30 July 2024, most likely between 18 July and 8 August**.
- **A second, separate check gives the same date.** The Palomar telescope (ZTF) took pictures of that part of the sky on many nights that summer. I wrote down the test first, then measured the asteroid in them. It was normal on 29 and 31 July and about 1.7 times as bright as normal from 3 to 5 August on. The best start is **30 July, between 24 July and 4 August**. A steady brightness all summer fits far worse (chi-square 46 against 16, for 22 nights).

![Palomar brightness](date.png)

*Each point is one night, in green and red light together. "Normal" comes from the same asteroid in October 2019 and one night of March 2022, and is good to about 10 to 20%. Nights with an error above 0.5 are left out here; all are in `ztf_by_night.csv`. The black line is the best fit.*

- **How much:** on 16 August the dust reflected about 60% as much light as the asteroid itself. That is roughly 1 to 20 million kilograms if the grains are 0.1 to 1 mm across. The grain size is an assumption, and the answer scales with it.

## What is not proven
- **Why it happened.** A hit by a small rock, a spin fast enough to shed its surface, and buried ice are all possible. It was about a year past its closest point to the Sun, so there is no clear sign of ice.
- **Whether it has happened before or will again.** No earlier year has good coverage at the same point of the orbit.
- The deep picture is a single exposure. The case rests on it together with the brightness record of four telescopes and the two Catalina nights.
- **Slow or sudden.** The Palomar nights fit a rise within about a week. A slower release that began in late July is not ruled out.
- Its spin is unknown.

A deep picture of it now, and one near its next closest approach to the Sun in December 2028, would help most.

## Mistakes I made on the way
- I first counted a tail on 1 November 2024. A faint star sits in exactly that direction, so I withdrew that night.
- Quiet-year Catalina pictures from March 2022 seemed to show a weaker "tail" too. Those turned out to be background stars.
- I first wrote in my log that Palomar had no public pictures of that place after 2020. My search had failed; there are more than 60 from that summer.
- The nights of 3 and 24 September 2024 have faint stars on the same side in some frames, so I do not count them as clean.

## Files
`brightness_by_night.csv` has the nightly averages, `ztf_by_night.csv` the Palomar ones. `rules_and_log.md` has the rules, the predictions and every correction as they were written. `code/` has the programs; they expect files and paths from the PC they ran on, so read them as a record.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed. Data: Minor Planet Center and the surveys that report to it, NOIRLab Astro Data Archive (DECam, DELVE), Catalina Sky Survey through the SBN CATCH archive, Zwicky Transient Facility through IRSA, DESI Legacy Surveys DR10, Pan-STARRS1, JPL Horizons, and the CADC Solar System Object Image Search.*
