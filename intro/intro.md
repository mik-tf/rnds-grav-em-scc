---
title: "When gravity and light ring together: charged black holes and the limits of prediction"
description: "An introduction, almost without equations, to a computer-assisted theorem on coupled gravitational and electromagnetic waves around charged black holes in an expanding universe."
author: "Michaël Perreault"
date: "2026-12-26"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
monofont: "Latin Modern Mono"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "When gravity and light ring together"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

**Abstract.** Around a charged black hole, gravitational waves and light do not travel separately: each creates the other. How fast this mixture fades decides how rough it is at the inner horizon, the place where the equations of physics stop predicting. This text explains, almost without equations, a computer-assisted theorem which shows that the answer depends on the black hole. For one small open set of black holes the waves fade fast enough to cross with finite energy. For another they do not.

**Keywords.** black holes; strong cosmic censorship; gravitational waves; quasinormal modes; computer-assisted proof; introductory text.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25643737](https://doi.org/10.5281/zenodo.25643737). License CC BY 4.0.*

# Where prediction stops {#sec.stop .unnumbered}

Einstein's equations share a virtue with the older laws of physics. Tell them the state of the world at one moment, and they tell you what follows. A charged black hole puts this virtue in doubt. Behind the event horizon, the surface of no return, it has a second surface called the **Cauchy horizon**. Up to that surface everything is determined by the past. Beyond it the equations allow many continuations and choose none.

Roger Penrose suggested that such a place cannot survive in nature. Any small disturbance that falls into the black hole should grow without limit at the Cauchy horizon and end spacetime there. This is the idea of **strong cosmic censorship**. Demetrios Christodoulou gave it a sharp form [Chr]: a typical disturbance should have infinite energy at the Cauchy horizon, so that the equations cannot be continued past it even in a weak sense.

# A race between two rates {#sec.race .unnumbered}

Two effects compete. A disturbance that falls in late reaches the Cauchy horizon squeezed and amplified, at a rate written $\kappa_-$. Outside the black hole, meanwhile, disturbances die away. If the universe expands at an accelerating pace, as ours does, they die away exponentially, at some rate $\alpha$.

All that matters is the ratio $\beta=\alpha/\kappa_-$, and the dividing line is one half. If $\beta$ is less than one half, the amplification wins, the energy at the Cauchy horizon is infinite, and prediction is safe. If $\beta$ is more than one half, the disturbance arrives faint enough to cross with finite energy.

In 2018, computations by Cardoso, Costa, Destounis, Hintz and Jansen indicated that black holes with nearly the largest possible charge lie on the wrong side of this line [CCDHJ]. They used a simplified wave. Dias, Reall and Santos then studied the real thing, gravity and light together, and found the same failure in a more severe form [DRS].

# Gravity and light, mixed {#sec.mixed .unnumbered}

Why together? A charged black hole is surrounded by an electric field. A passing gravitational wave shakes this field, and a shaken electric field emits light. In return, light passing through the field disturbs gravity. Neither wave can exist alone.

There is a useful order in this mixture. Two particular blends of gravity and light travel independently of each other. Each blend also comes in two versions, which behave differently when the picture is reflected in a mirror. That makes four waves for each angular pattern, each with its own equation.

A struck bell sounds a few fading tones, and so does a black hole. Its fading tones are called **quasinormal modes**. The slowest of them sets the rate $\alpha$. So the question becomes: how slowly can any tone of these four waves fade?

# What is proved {#sec.proved .unnumbered}

![The tones of a black hole. Pitch runs from left to right, and lower means a faster fade. In the shaded band there is no tone at all. The dashed line is the threshold one half.](figures/strip.png)

<!-- audio-description: A horizontal band is shaded at the top of the picture, just below the level of zero fading. No tone lies in the band. The threshold of one half runs inside the band as a dashed line. The computed tones all lie well below the band. -->

The paper [CGE] proves a statement on each side of the line.

**Fast fading.** Take a black hole whose inner horizon has 95 percent of the radius of its outer horizon, in a universe whose cosmological horizon is twice as large as the black hole. For it, and for every black hole in a small neighbourhood, no tone of any of the four waves has $\beta$ below three fifths. This covers every angular pattern a gravitational wave can have, and there are infinitely many. Three fifths is more than one half, so the mixed waves of each angular pattern cross the Cauchy horizon with finite energy.

**Slow fading.** Take a black hole with much less charge, whose inner horizon has 30 percent of the radius of the outer one, in a universe nine and a half times as large as the black hole. For it, and again for every black hole in a small neighbourhood, there is a tone with $\beta$ below eight hundredths. It does not oscillate; it only fades. It is far below one half, and the paper checks that this tone really does become rough at the Cauchy horizon. For almost every smooth disturbance the energy there is therefore infinite.

Both statements hold on open sets. A small change of mass, charge or expansion does not alter them.

# How two of the four waves come for free {#sec.mirror .unnumbered}

The two mirror versions of a wave obey equations that look very different. One is short, the other is long and awkward. In the 1970s Chandrasekhar noticed that, for black holes in a universe without expansion, they nevertheless have the same tones [Cha].

The paper gives a short proof that includes the expansion. There is an explicit recipe that turns a solution of the short equation into a solution of the long one, and back. The recipe respects the behaviour at every horizon, including the Cauchy horizon. A tone of one is a tone of the other, and if one is rough so is the other. It is then enough to study the two short equations.

# How a computer can prove something {#sec.computer .unnumbered}

Usual computer arithmetic rounds its results, and a rounded number proves nothing. The programs here never store one number. They store two, a lower and an upper bound, and they round the first down and the second up. The true value is always between them. The same method handles a whole range of black holes at once, since a range is just a wider pair of bounds.

To show that a tone exists, the programs follow a quantity that vanishes exactly at a tone. They find it certainly positive at one rate of fading and certainly negative at a slightly different one. Somewhere in between it must be zero.

To show that no tone exists is harder, because infinitely many patterns and pitches must be excluded. Here an argument on paper comes first. It finds a quantity that must always grow along the wave, and yet must begin and end at zero if the wave is a tone. That is impossible. What is left for the computer is to check that the quantity does grow, and this turns into finitely many inequalities.

The programs were translated for the machine in two different ways, and both versions gave identical results. A separate calculation by another method looked for tones and found none where the proof says there are none.

# What is not proved {#sec.limits .unnumbered}

The black holes in question are special. The first set lies close to the largest possible charge, and real black holes are thought to carry almost none.

The waves are small ones on a fixed background. The full equations, in which the waves change the black hole itself, are not treated. The theorem speaks of the four basic waves from which the disturbance of spacetime is computed, not of that disturbance itself, whose roughness also depends on the coordinates chosen. The finite energy in the first statement is shown for each angular pattern, and for finitely many together, not for all of them at once.

Finally, the initial disturbances are smooth. Dafermos and Shlapentokh-Rothman have shown that if rougher ones are allowed, the amplification wins again [DSR].

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# References {#sec.references .unnumbered}

[CCDHJ] V. Cardoso, J. L. Costa, K. Destounis, P. Hintz, A. Jansen, *Quasinormal modes and strong cosmic censorship*, Phys. Rev. Lett. 120 (2018), 031103, [arXiv:1711.10502](https://arxiv.org/abs/1711.10502).

[CGE] M. Perreault, *Coupled gravito-electromagnetic quasinormal modes and linearized strong cosmic censorship on Reissner-Nordström-de Sitter black holes*, version 1.0, 2026. The paper that this text introduces.

[Cha] S. Chandrasekhar, *The Mathematical Theory of Black Holes*, Oxford University Press, 1983.

[Chr] D. Christodoulou, *The formation of black holes in general relativity*, EMS Monographs in Mathematics, European Mathematical Society, Zürich (2009), [arXiv:0805.3880](https://arxiv.org/abs/0805.3880).

[DRS] O. J. C. Dias, H. S. Reall, J. E. Santos, *Strong cosmic censorship: taking the rough with the smooth*, J. High Energy Phys. 2018, no. 10, 001, [arXiv:1808.02895](https://arxiv.org/abs/1808.02895).

[DSR] M. Dafermos, Y. Shlapentokh-Rothman, *Rough initial data and the strength of the blue-shift instability on cosmological black holes with $\Lambda>0$*, Class. Quantum Grav. 35 (2018), 195010, [arXiv:1805.08764](https://arxiv.org/abs/1805.08764).
