# Weighing 155 asteroids with the flybys of 11,018 small ones

When a small asteroid passes a big one, the big one's gravity bends its path by a hair. Years later the small one is a few kilometres off. From many such bends you get the weight of the big one, and with its size you get what it is made of.

I used three sets of positions together: the Gaia satellite (Data Release 4, 2014 to 2020), some 20 telescopes on the ground up to 2026, and the first public positions of the Vera Rubin telescope (2025). I found nobody who had used Rubin positions for this before. The rules and checks were written down before any mass was looked at.

![Comparison with other masses, and densities by type](masses.png)

**The table:** [masses.csv](masses.csv), 155 asteroids weighed to better than 1 part in 5. For 89 of them the error is under 10%.

## Does it hold?

| Check | Result |
|---|---|
| Ceres, against the Dawn spacecraft | 0.03% apart (0.9 errors) |
| Vesta, against the Dawn spacecraft | 0.01% apart (0.1 errors) |
| 8 asteroids weighed by a moon or a spacecraft ([Vernazza et al. 2021](https://www.eso.org/public/archives/releases/sciencepapers/eso2114/eso2114a.pdf)) | all within 1.3 errors |
| 149 asteroids in the [NASA/JPL list of 2025](https://iopscience.iop.org/article/10.3847/1538-3881/ae0cc9) | none more than 3 errors apart, typical difference 0.8 errors |
| Gaia alone against the ground telescopes, 100 asteroids | none more than 3 errors apart |
| Half of the small asteroids against the other half, 133 asteroids | none more than 3 errors apart |
| "Ghosts": about 250 made-up asteroids with no mass, weighed the same way | all zero within 4 errors, as they should be |

The JPL list uses many of the same telescope positions, so its agreement is a check of my programs more than of nature. The spacecraft and the moons are the independent check.

One known disagreement: (762) Pulcova. Its moon says 1.9 (in units of a billion billion kg), I get 3.1 +- 0.4 and JPL gets 3.0 +- 0.4. Something about that asteroid or its moon is not understood.

## What is new

**Not in the JPL list or the Gaia DR4 list, and no other mass from a flyby found.** (Models of the planets' orbits carry rough masses for a few hundred asteroids. I have not compared these three with all of them.)

| Asteroid | Mass, billion billion kg | Density, g per cubic cm | Rests on |
|---|---|---|---|
| (936) Kunigunde | 0.046 +- 0.003 | 1.3 +- 0.8 (its size is badly known) | one flyby by (5346) Benedetti in 2020, at 60,000 km |
| (586) Thekla | 0.44 +- 0.04 | 1.2 +- 0.1 | mostly one flyby by (15134) in 2021 |
| (329) Svea | 0.44 +- 0.08 | 2.5 +- 0.6 | one flyby by (53009) |

These three rest on a single small asteroid each. My own rule asks for two, so they count as weaker, however small the error looks. Kunigunde and Thekla were seen by Rubin and by the other telescopes separately, with the same answer.

**Sharper:** 25 asteroids have an error at least 1.5 times smaller than in the JPL list, among them (2) Pallas, (511) Davida, (31) Euphrosyne, (69) Hesperia and (503) Evelyn. 22 of them have two witnesses. (1952) Hesburgh, only 38 km wide, goes from 5 to 18 errors: 0.051 +- 0.003 billion billion kg, density 1.8.

**Densities by type** (weights over 8 errors, density better than 20%): dark P and D types 1.7, C types 1.7, stony S types 2.9, M types 3.5 with a wide spread. That is what earlier work found with fewer asteroids.

## Two things that made it possible

- The ATLAS telescopes use star positions of 2015 ([separate page](../atlas-star-motion/README.md)). Without a correction this bends exactly the kind of path that is needed here.
- Every telescope was graded by year and star catalogue against Gaia orbits, so good and bad positions get the right weight.

## Checked again: the wrong telescope clocks

The same evening I found that all positions of the ZTF telescope before 29 December 2020 carry a time about 15 seconds off ([separate page](../telescope-clocks/README.md)). These positions were in the weighing. So all 11,018 small asteroids were run again without them. Of 201 masses known better than 5 errors none moved by more than 0.21 of its error (median 0.05). Ceres 62.6471 became 62.6478, Vesta 17.2873 became 17.2875. The list stands as it is.

## Limits

- Errors are widened by the scatter of the ghosts (1.15). A mass from one flyby can still be wrong if that small asteroid met something unknown.
- Sunlight pushes small asteroids a little. That is not in the fit. For most it is far below the bends used here.
- Densities also need the size, which is often the weaker number. Sizes are from the SsODNet collection.

Rules and full log: [rules_and_log.md](rules_and_log.md). Code: [code](code), with the paths of my computer.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
