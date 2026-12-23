# Ordinary asteroids are clean: three searches for hidden dust, all empty

Fewer than about 100 asteroids are known to shed dust like a comet. Are there many more that do it too faintly to be noticed? I looked in three ways, with rules written down before each look. The answer each time was no. These are limits, and limits are useful: they say how rare or how faint such activity must be.

## 1. Do 5% of ordinary asteroids have faint tails? No

In 2011 a [survey of 924 asteroids](https://arxiv.org/abs/1108.3095) found no single active one, but a slight excess of light on the side away from the Sun. The authors concluded that about 5% of ordinary main-belt asteroids may carry very faint tails. I found one later test (2022, 319 asteroids), which gave no limit on the 5%.

I measured 4,078 asteroids in 69 pictures of the 4-metre Blanco telescope, 4 to 8 arcseconds from each asteroid, the same distance as in 2011. The side away from the Sun was compared with the side towards it. Stars of the same pictures and the same asteroids at right angles were the controls.

![What 5% with tails would look like, and what was measured](tail_test.png)

| Strength of the tail (share of the asteroid's light) | 5% of asteroids would give | Measured, away from the Sun | Share of asteroids with such a tail, 95% limit |
|---|---|---|---|
| 2% | 3.9 | -1.2 +- 1.0 | under 2.1% |
| 3% | 3.3 | -0.6 +- 0.7 | under 1.7% |
| 5% | 3.3 | -0.2 +- 0.5 | under 1.2% |
| 10% | 3.0 | -0.1 +- 0.3 | under 0.8% |

The direction behind the asteroid on its orbit, where older dust collects, shows nothing either. Fake tails painted into real pictures were found again at the strength in the second column.

For tails of only 1% of the light this test is too weak to say anything.

## 2. Do the icy Themis asteroids leak a thin haze? None seen

Some asteroids of the Themis family have water ice, and a few of its relatives act like comets near the Sun. The first 551 pictures gave a hint of extra light at 3 errors. So I wrote down one test and took 1,000 fresh pictures. The hint was gone: -0.009 +- 0.029% of the asteroid's light. The hint was chance.

With all 4,545 pictures, near the Sun against far from it, 2 to 4 arcseconds from the asteroid:

| Group | Extra light near the Sun |
|---|---|
| Themis-like | -0.008 +- 0.035% |
| Other outer belt | -0.019 +- 0.023% |
| Inner belt | -0.021 +- 0.014% |

## 3. Is there a hidden comet among 90,417 asteroids? None found

Every asteroid in the same 4,545 pictures was compared with stars of its picture (NOIRLab Source Catalog, 2012 to 2019). 29,968 of them were seen at two places or more, which the rule asks for. Everything that stood out had an ordinary cause: a faint star next to it, or the glare of a bright one. The last four were looked at in the real pictures.

The method finds known active asteroids with haze close to them, (6478) Gault and (457175). It misses long thin tails such as that of (62412).

## Also

(279870) 2001 NL19 was named in 2022 as possibly active in November 2018. At its next pass by the Sun, in 100 usable public pictures from August 2023 to January 2024, it shows no tail (+0.2 +- 0.5% away from the Sun) and no brightening over about 0.1 magnitude.

## What this does not say

- Nothing about tails under 2% of the light, or closer than 4 arcseconds (first search).
- An asteroid that was active only between the pictures is missed.
- The first search has its own noise estimate from the asteroids themselves. A second, simpler method (a plain average) agrees but is weaker.

Log with every step, change and mistake: [rules_and_log.md](rules_and_log.md). Code: [code](code), with the paths of my computer.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
