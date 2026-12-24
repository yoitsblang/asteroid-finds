# Hidden comets in the asteroid belt: fewer than 1 in 18,000

Near the Earth there are objects that look like plain asteroids, with no tail and no haze, but whose paths bend as if gas were leaking out. They are called [dark comets](https://arxiv.org/abs/2412.07603), and 14 were known in 2024. Many of them are thought to [come from the asteroid belt](https://arxiv.org/abs/2407.01839). So I looked for them there: does any ordinary asteroid in the belt get a push that sunlight can't explain?

**Result: of 150,017 main-belt asteroids, two pass all my rules, and both only just. Two weak cases among so many can be chance, so I don't claim them. What is solid is the limit: objects pushed like the five big dark comets make up fewer than 1 in 18,000 of these asteroids (95% confidence).**

![Limit on hidden comets](dark_comet_limit.png)

*Blue: the largest share of asteroids that could still have a push of that strength. Orange: the pushes along the path of the five big ("outer") dark comets, from the 2024 paper.*

This is a different search from the one in [quiet-asteroids](../quiet-asteroids/README.md), which looked for haze in pictures. This one looks at the paths. I found no earlier search of this kind in the belt. The papers on dark comets that I read cover objects near the Earth.

## How it works
Gas that leaks out pushes an asteroid a little, all the time. If the push goes along its path, the asteroid runs ahead or falls behind, and the gap grows with the square of the time. I fitted the paths of 159,499 asteroids to the new Gaia positions (2014 to 2020) together with all positions from the ground since 1993, once with and once without such a push. The usual error of a push is 0.4 in ten trillionths (4.2e-14) of an AU per day squared. The five big dark comets have 2.5e-13 to 7.6e-12.

The rules were written down before I looked:
- the push is at least 5 times its error,
- the old and the new positions each show it on their own, in the same direction, at 2.5 errors or more,
- it is at least twice as strong as the strongest push sunlight can give.

## Does the search really find such things?
I hid fake pushes in the real positions of 100 ordinary asteroids and ran the whole search on them.

| Fake push (AU per day squared) | Found, of 100 | Expected |
|---|---|---|
| 3e-13 | 78 | 85 |
| 1e-12 | 100 | 99 |
| 5e-12 | 100 | 100 |
| 3e-11 | 100 | 100 |

The strengths came out right too. And 17 near-Earth asteroids whose push NASA's JPL has measured came out the same here, except one (Phaethon, which passes very close to the Sun).

## The limits
Two finds are allowed for, whether they are real or not. The three weakest pushes and the average in the last line are lowered by 78/85, because the test with fakes found a little less than expected there.

| Push along the path | Asteroids that would have shown it | Share of the belt, 95% limit |
|---|---|---|
| 1e-13 | 12,829 (9%) | under 1 in 2,000 |
| 2e-13 | 57,795 (39%) | under 1 in 9,000 |
| 3e-13 | 88,343 (59%) | under 1 in 14,000 |
| 5e-13 | 126,081 (84%) | under 1 in 20,000 |
| 1e-12 and more | 142,753 (95%) and more | under 1 in 22,000 |
| like the five known big ones, on average | 79% | under 1 in 18,000 |

For an asteroid 3 km wide in the middle of the belt, a push of 3e-13 is about 17 newtons. That is what 35 grams of gas a second would give if it all blew one way along the path. Real gas leaves in many directions, so a real leak could be many times larger and still stay hidden.

## Two for the watch list
| Asteroid | Size, about | Push along the path | Errors | Without Gaia | Weakest value with any one telescope or year left out |
|---|---|---|---|---|---|
| 66054 | 4 to 6 km | +2.6e-13 | 5.0 | 3.5 | 4.2 |
| 217759 | 2.5 km | -2.9e-13 | 5.4 | 4.0 | 3.6 |

Both stay when the [wrong telescope clocks](../telescope-clocks/README.md) are taken out (5.0 and 5.6 errors). By pure chance there should be 0.1 cases over 5 errors. But my errors have a slightly wider tail than pure chance: between 4 and 4.5 errors there are 27 asteroids where chance gives 8.6. So a false alarm or two is quite possible. The Rubin telescope will measure both many times in the next years, and that will settle it.

## What this doesn't say
- It covers numbered asteroids that Gaia sees, nearly all between 1.8 and 8.5 km wide. Most dark comets near the Earth are only metres to tens of metres wide. Nothing is known here about objects that small.
- The push is assumed to weaken with the square of the distance from the Sun. That is also how the dark-comet papers define it. But water ice gives off much less gas in the belt than near the Earth, so an icy object could be quiet out there and wake up closer to the Sun. That would fit this result.
- Only pushes along the path are tested well. Pushes away from the Sun or out of the plane are measured 10 to 130 times worse.
- Known active asteroids in the sample (176P, 62412, Gault, Scheila, Griseldis) show no push over 3 errors either.

## Files
`code/`: the search (`dark.py`), the careful fit (`full.py`), leaving out telescopes and years (`jack.py`), Gaia left out (`gonly.py`), the fakes (`inject.py`), the limits (`limit.py`, `limit2.py`). `rules_and_log.md`: the rules and what happened when.

Data: ESA Gaia, the Minor Planet Center, JPL planet positions.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
