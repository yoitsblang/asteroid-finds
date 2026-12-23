# Super-fast spinning asteroids: rules and expectations
Written 23 December 2026, 00:49, before any asteroid was searched. Chat "Genome Hunt, continued".

**Question.** Which sizeable asteroids spin faster than about 2.2 hours, the speed at which a loose pile of rubble flies apart? Durech & Hanus (October 2026, 326,840 asteroids) searched 2 to 10,000 hours. The Gaia DR4 team (Cellino 2026) threw out everything under 2.4 hours. The largest search below that (Vavilov, October 2026) had about 9,400 asteroids from Rubin.

**Data.** (1) Ground: the Minor Planet Center's bulk file of 3 June 2026: ATLAS, ZTF, Pan-STARRS, Catalina, Rubin. TESS is left out (exposures too long). (2) Space: Gaia DR4 brightness per transit, 2014 to 2020. The two are independent.

**Search.** Each season separately, one wave per season (free height and phase), each survey and band with its own zero point and phase-angle slope. Evidence S = summed log likelihood gain. Light-wave frequency 1 to 1000 per day. Two humps per turn assumed, so spin = 48/f hours; "fast" means f above 21.8 per day (spin under 2.2 h).

**Stage 1 (ground only).** Best peak over all frequencies is fast; S at least 10 above the best slow peak (1 to 21.8 per day); S at least 8 above the highest peak in 10 shuffled copies.

**Stage 2 (independent).** At the stage 1 frequency, inside its own error window, Gaia shows a wave that at most 1 in 1000 random fast windows of the same asteroid matches or beats; OR two different ground surveys each show it by themselves at that same standard. Without this a candidate stays "unconfirmed" and is not claimed.

**Stage 3 (try to break it).** Shape check for three, four or more humps per turn (which would make the real spin slower), known aliases (whole numbers per day, exposure spacing), blends with stars, wrong asteroid, the size from its brightness, published spins (SsODNet, LCDB), and a separate code.

**Controls.** Known fast spinners (LCDB and the Rubin papers: 491384, 566130, 676624, 335433, ...) must come back at the published spin. Fakes: the same search on 20,000 asteroids with the brightness values shuffled inside each season; if more than 1 passes stage 1, the bar goes up before any real candidate is read. Planted waves measure what is missed.

**Expectation.** Ground stage 1 passes: 20 to 200. Confirmed by stage 2: 3 to 60. Most confirmed ones just under 2.2 hours, not minutes. If none is confirmed, that is reported as the result, with the limit the planted waves give.

## Known spinners, first look (23 December 2026, 01:07; asteroids 1 to 46,213)
Published fast spinners come back when their waves are real: 2343 (2.107 h), 2565 (2.149), 25626 (2.086), 35834 (2.005), 40511 (1.952), 44145 (1.738).
Not expected: for about 20 "fast" ones in LCDB (quality 2) the strongest wave has twice the published period (e.g. 9150 Zavolokin 1.854 published, 3.708 here, S 291 against 61). They look like ordinary 3 to 4 hour spinners listed at half their period. To be tested with Gaia.

## Change of order, 23 December 2026, 01:24, before any result was read
The search runs in two parts to get answers sooner: part 1 up to 150 light waves per day (spins slower than 19 minutes), part 2 from 150 to 1000 (19 down to 2.9 minutes). Each asteroid uses at most about 1,000 measurements (its best seasons). Rules unchanged; the shuffled control is run for each part.

## First batch, 23 December 2026, 01:41: asteroids 150,000 to 199,999 (49,638 searched)
Stage 1 passes 45; confirmed by independent data (rule above) 24. Not yet compared with published spins, not yet through stage 3, scrambled fakes not yet run. Expected 20 to 200 passes over everything: this one batch alone gives 45, so the expectation was too low.

## Blind outside checks, 23 December 2026, 01:45
Of the 45, five have any published spin at all. Three of the five are the same fast spin found by other people with other telescopes: 165433 (TESS, Vavilov & Carry 2025, 2.0831 h; here 2.0832), 193811 (Rubin DP2, 1.669 h; here 1.6703, and only "unconfirmed" by my own rule), 157240 (Gaia DR3, Tropynin, 2.0219 h, given there only 21 % odds). A fourth, 162764, was published from TESS at 2.3256 h; TESS took a picture every 30 minutes then, and 2.3256 h is the mirror image of 1.7558 h about that limit (48 - 27.34 = 20.66 waves a day against 20.64), so TESS supports the fast spin too. The other published values on these asteroids are slow TESS/Gaia spins that do not fit the ground data.
Suspicion raised before stage 3: four of the "unconfirmed" ones (199377, 175655, 190734, 169422) sit at 79 to 97 waves a day, i.e. 15 to 18 minutes, which is the pause between Pan-STARRS exposures. My scan starts at 1 wave a day, so a very slow change could leak in there. Stage 3 must scan 0.02 to 1 per day as well.

# Side search: fast spinners hiding in the TESS lists. Rules written 23 December 2026, 01:49, before running
**Idea.** TESS took one full picture every 30 minutes in its first two years (48 a day) and every 10 minutes in the next two (144 a day). A brightness wave faster than half of that shows up as its mirror image: f appears as 48 - f. A big asteroid with a true spin under 2.0 h therefore gets a published TESS spin that looks ordinary (2 to 50 h). 162764 is one such case found by accident tonight.
**Test.** For each of the 73,067 numbered asteroids with a published spin q (SsODNet table), light waves f_T = 48/q. Look in the ground data at 48 - f_T and 144 - f_T, within 0.08 a day (TESS sees an asteroid for about two weeks). Pass 1: S in that window at least 15, at least 10 above the ground data at f_T itself, and at least 5 above the best slow wave (1 to 21.8 a day). Pass 2: beats 999 of 1000 random fast windows of the same width in the same data.
**Control for chance.** The same with fake mirrors: 47 - f_T, 49.5 - f_T, 143 - f_T, 146.5 - f_T (nothing should be there). The number of real passes must be well above the average of the fake mirrors, or nothing is claimed.
**Expectation.** 5 to 40 real, against under 5 for each fake mirror.
**Correction before the run (seen on the one known case, 162764):** two of the fake mirrors (47, 143) were exactly one a day away from the real ones, so a true spin would show up there through its daily echo. Fake mirrors are now 46.4, 49.6, 142.4 and 145.55.

## Control with other teams' fast spinners, 23 December 2026, 01:52 (rubin_ctl.py)
First version of this note was wrong: the archive does contain Rubin's own measurements (code X05, up to June 2026), so for some asteroids I was looking at the same data twice. Redone with every Rubin point removed: 19 of Rubin's numbered fast spinners have at least 30 usable points from other telescopes, and 5 of the 19 show the published wave: 4476 (2.0461 h, S 133), 193811 (1.6702 h, S 36), 676624 (0.1129 h = 6.8 minutes, S 35), 110253 (2.1026 h, S 20), 849371 (1.3927 h, S 18). The other 14 are not contradicted, they have few points or a small wave. So older telescopes do hold real spins down to minutes, but only for the clearest ones. Consequence for my own list: Rubin counts as one survey like the others in stage 2, never twice. Euclid's 41450 (1.922 h): nothing seen. The published 9150 at 1.842 h: nothing seen (the archive says 3.708 h).

## Scrambled asteroids, 23 December 2026, 02:55
The whole search was repeated on scrambled brightness for the same asteroids numbered 50,000 and up (17 of 18 batches, not only the 20,000 promised). Stage 1: 12 pass, against 475 real ones. That is under 1 per 20,000, so the bar stays where it is. Stage 2 (independent data): 0 of the 12, against 180 real ones.
Limit of this test: scrambling removes any fault that repeats in time (exposure spacing, for example). Those are tested by leaving out one survey or one season at a time.

## Correction, 23 December 2026, 02:56
1. **Wrong count above.** The scrambled run covered 37,875 asteroids (every fifteenth), not all of them. 12 passes there means about 180 chance passes among the 475 real stage 1 passes. By the written rule the bar had to go up before any candidate was read. I had already read them, so this is a break of my own rule and is said here.
2. **The scrambled stage 2 test was not a test.** It judged the scrambled frequencies on the unscrambled brightness. "0 of 12" is withdrawn.
3. **Two ground surveys are not fully independent of stage 1**, because stage 1 found the frequency in those same surveys. Only Gaia is.
**New bar:** S at least 14 above the highest of the 10 shuffles (was 8). Scrambled asteroids: 12 at 8 or more, 4 at 9, 1 at 10, 1 at 11, 0 at 12. Three more scrambled sets of the same size start now to measure the tail. At 14 there are 353 real asteroids; 170 of them also pass stage 2. "Confirmed" from here on means this bar plus stage 2 plus stage 3.
**Gaia as the only fully separate judge:** of 89 asteroids 25 or more above the shuffles, Gaia alone gives p under 0.05 for 64 (4 or 5 expected by luck) and under 0.001 for 26 (0.1 expected).

## Scrambled sets, final count, 23 December 2026, about 03:44
Four scrambled sets, 155,272 asteroids in all (a quarter of the real search): 48 at 8 or more above the shuffles, 6 at 10, 3 at 11, 1 at 13 (13.9), 0 at 14. The bar of 14 stays. Honest reading: up to a few chance passes of stage 1 are possible in the full search at 14 (the 95 % limit from 0 in a quarter is 12), against 441 real; stage 2 and the "secure" rules cut that much further.

## Families, question written 23 December 2026, about 03:44, before the count
26 of the 58 bar-passing asteroids with a listed family are Nysa. Question: is that more than among asteroids equally easy to search? Test: for each of the 240, take the 200 searched asteroids nearest in H, orbit size a and number of points (scaled by their spread); compare family shares. Also by colour type where listed. Claim only if the odds of the excess are under 1 in 1000 after counting every family tried.

## Planted waves, 23 December 2026, about 03:48 (1,600 asteroids, 6,361 plants)
Found (bar 14) for swing 0.15 / 0.25 / 0.35 / 0.50: H under 16: 17, 52, 76, 90 %; H 16 to 17: 0, 14, 35, 62 %; H 17 to 18: 0, 3, 17, 48 %; fainter: 0, 0, 2, 25 %. Of everything found, the spin was exactly right in 95 % and right up to whole daily echoes in 99.9 %; after stage 2 98 % and 100 %.
Families: Nysa 26 against 19.3 in matched look-alikes (p 0.12): no excess. Vesta 4 against 16.4 (p 0.0005 before counting about ten families tried, so about 0.005): under the written bar, not claimed. Colour types: no difference (S 47 against 53, C 16 against 19).

## How common, 23 December 2026, about 03:49 (not planned beforehand, so exploratory)
Bar-passing asteroids with swing 0.3 or more, divided by the share of planted waves of 0.35 and 0.50 found and confirmed. H 14-15: 2 of 47,257 (share found 0.84), 1 in about 20,000 (95 %: 5,500 to 160,000). H 15-16: 7 of 118,290 (0.62), 1 in 10,500 (5,100 to 26,000). H 16-17: 25 of 222,339 (0.27), 1 in 2,400 (1,600 to 3,700). H 17-18: 32 of 163,915 (0.10), 1 in 500 (350 to 720). Ranges are counting errors only.

Note, 23 December 2026, 04:00: the clock times on the last four headings were first written from memory and ran up to 15 minutes ahead. They are corrected to the real clock above ("about"). The order of the entries is unchanged.

## Referee, 23 December 2026, 04:15 (separate Claude session, scripts in review_fast/)
Frequencies hold for all 37 with every night's zero point free. 88338 and 97172 prefer four humps (p 0.002 and 0.004), so they leave "secure": 35 secure, 27 without a known earlier publication. The rate numbers of "How common" were wrong at the faint end, because planted 0.35 waves have a true average swing of 0.27, under the cut of 0.3. Redone by the referee with 5,050 more planted waves: 4.6, 9.4, 32 and 96 per 100,000 for H 14 to 18 (was 5, 9.5, 42, 200). In the inner belt alone 26, 38, 84, 125. Belt mix explains part of the rise.
Dedicated follow-up by others (Novakovic and Gutierrez 2025) confirmed 4 of 14 earlier candidates: 44145 (also secure here, same spin), and 2024, 29930, 31029, which this search does not pass (31029: right fast peak, S 39, but a slow echo at S 45). None of the ones they reclassified passes here.

## Outer belt, question written 23 December 2026, 04:17, before the expected numbers were worked out
Beyond 2.82 au only 1 of 185,912 searched asteroids passes with swing 0.3 or more, against 65 of 434,000 closer in. Farther asteroids are fainter at the same size, so fewer would be found anyway. Test: use planted waves to get the share found per H and distance; multiply by the rate of the middle belt (2.5 to 2.82) at the same H; compare with 1. Claim only if the expected number is above 8 and also when only H under 16 is... not possible, too few there. Report whatever comes out.

**Outer belt, result:** expected beyond 2.82 au at the middle belt's rate 7.6 (H 14 to 18 together), at the inner belt's rate 18; found 1. The written bar was more than 8 expected at the middle rate, so this is a hint and not a claim. Three plain explanations fit: outer asteroids are darker, so larger at the same H; sunlight there is weaker, so spin-up is slower; and looser, lighter material flies apart sooner.
