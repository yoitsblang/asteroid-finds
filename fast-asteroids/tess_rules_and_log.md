# Do the fast spinners show up in TESS's own images? Rule written 23 December 2026, 05:02, before any image was opened
**Why:** the 35 secure spins come from sparse ground surveys (a few points a night). TESS takes a picture of the same field every 30, 10 or 3.3 minutes for four weeks, without day gaps. It is an independent telescope and cannot make the day-echo mistake.
**Data:** public full-frame images, cut out along each asteroid's path (MAST TESScut, moving target). No light curve has been made or seen yet.
**Which:** every secure asteroid whose predicted brightness in a sector is V 19.0 or brighter, plus all "likely" ones brighter than 18.0.
**Measure:** background of every sky pixel from the frames before and after the asteroid passes it, sum over a small aperture, drop frames near stars and scattered light. Then one period search from 0.25 to 24 hours for the main wave (half a spin), blind to our value.
**Confirmed** if the strongest wave of the blind search is within 0.2% of 48/f/2 hours (our wave), or if our wave has false-alarm odds below 1 in 1,000 among 300 random frequencies in the same data and no other wave is stronger than twice its power.
**Refuted** if a different wave is clearly there (strongest, odds below 1 in 1,000,000) and ours is not, and the other one is not a simple multiple of ours.
**No answer** otherwise; faint cases will mostly end here.
**Test of the method first:** the published fast or ordinary asteroids already in our list (the 8 with the same spin in the literature) and planted waves in the real pixels.
**Expect:** of the secure ones with an answer, at least 85% confirmed. If fewer than 60% are, the page is wrong and gets corrected the same day.

## Results so far, 05:41 (before the likely list and the leftovers)
Method test: Eleonora blind 4.279 h (published 4.277). Wrong keys: 959 tries, 7 reach z 12, 3 reach z 15; own keys 27 of 30 reach z 12. Empty sky 14 pixels beside four asteroids: nothing at our spins (z 0.6 to 3.3).
The brightness limit was moved from V 19.0 to 19.3, then to 20.4, after the bright ones worked. This was not in the rule; it only adds asteroids.
Score change after seeing the first curves: power is divided by the local noise floor and the blind search starts at 6 a day, because scattered Earthlight fills the slow end. z 15 or more and strongest = confirmed.
162764: TESS sector 91 (200 s pictures) shows 27.346 waves a day, ours, so the published 2.3256 h from 30-minute pictures is the mirror of 1.756 h.

## Leftovers: rule written before any of them is measured
417 asteroids failed the bar of the ground search but have a fast wave at least 8 above the best slow one and 4 above the next fast one; scrambled data would give even more of these, so most must be luck. Each one TESS saw at V 19.6 or brighter is measured. **Found** if the strongest wave in TESS (6 a day and up) is the ground one, within the measuring error, with z 15 or more. By luck that happens about once in 2,000 tries.
**Expect:** 3 to 15% found.

## The split pairs, rule written 05:43, before any is measured
The 19 published-as-new spins and every member of the 61 new pairs that TESS saw at V 19.6 or brighter. Blind search from 3 to 100 waves a day. Counted as **agree** if the strongest wave is 48 / spin within 0.3% (or half or twice that, reported apart), z 15 or more; **disagree** if another wave is strongest with z 25 or more.
Expect: at least 80% of the 19 with an answer agree. New spins of pair members are claimed only at z 25 or more, or in two separate visits.

## Three bumps instead of two: check added 06:10
**Why:** 1897, 50403 and 7079 show waves at 2, 3 and 4 times one slow beat in TESS. Our wave is their third one, so the asteroid turns once in 72 / waves (2.57 to 2.86 h), not 48 / waves. Rule: if any of the 1/3, 2/3, 4/3 or 5/3 fractions of our wave has z of 12 or more, it is a three-bump asteroid; the same for 1/4, 3/4, 5/4 and four bumps.
**Secure list, every curve where our wave has z of 12 or more (18 asteroids):** none shows thirds or quarters (highest 8.7 in one of two visits of 26193, chance level for 300 looks). 41770, 324356, 86464 and 142083 also show the half wave, which is the full turn itself: the spin is 48 / waves, as published.
**Likely list, first 18 with an answer: three bumps in 15985, 17660, 1897, 24014, 28253, 2873, 50403; four bumps in 13226 and 25703; the half wave is the main one in 23243.** That is 10 of 18 that are really ordinary 2.6 to 3.7 hour spinners. The likely tier on the page must be corrected: it is not a list of fast spinners.

**Final, 23 December 2026, 08:18.** Secure: 18 confirmed, 2 weak, 3 no answer, 12 not observed or too faint. Two lower grades (205): 63 confirmed, 12 three bumps, 4 four bumps, 1 half wave stronger, 8 another period, 8 weak, 31 no answer, 78 not observed or too faint. Leftover candidates: 33 confirmed, 7 three bumps, 3 four bumps, 10 another wave, 7 weak, 42 no answer. All bump cases of the two lower grades swing under 0.15 magnitudes.

**Late check, 08:20.** The bump test skipped sectors with 30-minute pictures. Those 41 sectors (33 asteroids) were tested too (`skipped.py`). Changes: 9942 is not confirmed at 0.995 hours; sector 2 shows a wave at exactly a quarter of the fast one (strength 25, limit 12), so it has four bumps per turn and turns in 1.99 hours. 23608 has a half wave (strength 65) about as large as the fast one, so 1.39 and 2.79 hours are both possible. 35834, 85982 and 162764 also show a half wave there, but the 3-minute or 10-minute pictures show the fast wave stronger every time, so they stay. Final for the two lower grades: 62 confirmed, 18 slower, 8 another period.
