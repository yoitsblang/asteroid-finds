# Asteroid sizes from positions alone

**In short.** The sunlit side of an asteroid is brighter than the rest, so its light sits a little off its middle, towards the Sun. The bigger the asteroid, the bigger this shift. The Gaia telescope measures positions so well that the shift works as a ruler. It needs no heat measurement and no guess of how dark the surface is. I used it to check the size lists that everybody uses, which come mostly from heat.

**The main result:** asteroids that spin slowly are listed about 11 to 15% too big in the lists where the heat rule was fixed. In volume that is about 35 to 50%. Two separate ways give the same answer.

![Four charts: the ruler against the listed sizes, dark asteroids, slow spinners by list, and the tilt of the poles](sizes.png)

## What came out

1. **The ruler works, to about 10%.** In the main belt the shift points to the Sun in 99.4% of 2,005 asteroids over 20 km, and in 93% of 3,300 between 12 and 20 km. It follows the listed size. The roundest asteroids agree with a smooth dusty ball (0.94 +- 0.02 of a matt ball, 0.90 to 0.92 expected). All others show about 10% less, and I can't explain that. So the overall scale of the heat sizes is confirmed only to about 10%. (In the first chart one number, the overall scale, was set from the lists.)
2. **Slow spinners are listed too big where the heat rule was fixed.** A slowly turning asteroid gets hotter at noon than the usual rule says, so it looks bigger than it is. I wrote down beforehand which lists should show it. That is what came out:

| Slow spinners (over 50 h) against normal ones (5 to 20 h) | From the light shift | From comparing the published lists, without Gaia |
|---|---|---|
| All lists with a fixed rule | listed 15% too big (shift 0.873 +- 0.015; 697 slow, 1,444 normal) | 10.9 +- 0.8% bigger than the fitted sizes (545 slow, 1,145 normal) |
| Of these IRAS alone | 9% (0.914 +- 0.022) | 5.9 +- 1.4% |
| Lists with the rule fitted (WISE, four bands) | 4% (0.964 +- 0.016) | |

   Comparing slow and normal spinners of the same size, brightness, shape and distance lowers the first number to 12%, and the last one to about 2%. The comparison of the lists alone could not say which side is wrong. Gaia can: it is the fixed rule.
3. **Asteroids listed as very dark are, as a group, listed too big.** Much of that can't be avoided: heat sizes scatter by about 10%, and picking the darkest picks those that came out too big. That explains everything from 3.5% reflectivity up and more than half of it at 3 to 3.5%. Under 3% there is clearly more: the shift is 27% too small, where sorting gives about 11%. Star occultations, which use no heat, agree in part: where the heat says under 3.5%, they give sizes 7 +- 2% smaller (30 asteroids). Some asteroids really are that dark.
4. **The ruler feels the shape.** Asteroids that stand upright on their orbit show a larger shift than those lying on their side: 24% larger for long ones (I had written down 10 to 25%). For round ones it is 20 +- 8%, and I had expected under 8%, so that prediction failed. Read as a shape, the average asteroid is flattened to 0.8 to 0.9 of its shorter waist.

## How

- Gaia DR4 positions, all passages. For each asteroid the orbit (6 numbers) and the shift (1 number) are fitted together. The pulls of the planets and of the big asteroids are in the model.
- The shift is given as the size of a matt ball that would show the same shift. Real asteroids give about 0.86 of it for the listed size.
- Wide discs (over about 0.03 arc seconds) show too little shift in Gaia's position. A correction was fitted on half of the asteroids and tested on the other half. Discs over 0.06 are left out.
- Spins and shapes: Gaia DR4. Other sizes: SsODNet.
- Fixed rule: IRAS (Tedesco 2002), AKARI (Usui 2011), WISE after the cooling ran out (Nugent 2015 and 2016, Masiero 2017, 2020, 2021). Fitted for most: Masiero 2011 and 2014, Myhrvold 2022. Mixed, shown in the chart but not counted: Masiero 2012, AKARI 2018.

## What went wrong on the way

- Two of my first five predictions failed: the shift did not grow in proportion to the size (the reason is the wide discs), and the control at right angles to the Sun was not zero. A constant of 0.03 thousandths of an arc second along Gaia's scan explains that better than anything real.
- "No asteroid is darker than 4%" was my first reading. Withdrawn before it was published.
- A second AI program was told to break the first draft of this page. It found two serious faults. My argument with the star occultations went in a circle, and I had written that long shapes explain the missing 10%, though my own check said no. Both are gone. It also found that I had left out IRAS, which I had promised to test. It did confirm the result about slow spinners with its own code, and it added the comparison without Gaia.
- The test with the rotation periods first read a wrong column. That run is void.
- 40 asteroids came out far too small, 33 of them below zero, which is impossible for a size. Many have a light centre that jitters, the sign of a [moon](../hidden-moons/README.md). Without all jittering ones the results stay the same.

## Limits

- For one asteroid the shape alone scatters the answer by about 14%. This is a tool for groups and for finding doubtful sizes, not a better size for each one.
- That slow spinners are hotter at noon is textbook, and that fixed-rule sizes suffer from it was to be expected. New here, as far as I found, are the independent check, how big the error is, and the ruler itself. Earlier work treated the shift as an error to remove (Kaasalainen and Tanga 2004, Tuominen and others 2025, Gaia DR4). The nearest I found on the sizes is Fuentes-Muñoz and others 2024.
- The rotation periods come from Gaia DR4, and some long ones will be wrong. That would make the true effect bigger, not smaller.

## Files

- [sizes_from_light.csv](sizes_from_light.csv): 6,747 asteroids. `raw_km` is the plain result, also when it is weak or below zero: use this one for averages. `diameter_from_light_km` is filled in only where the shift is at least 2 errors strong (3,822). Averages of that column alone come out too big, because weak ones are missing.
- [rules_and_log.md](rules_and_log.md): the rules, written before each test, and everything that happened
- [code](code): the programs, with the paths of my computer (`page.py` computes the numbers on this page)

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
