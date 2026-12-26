# Wrong heights, old weather and the source of the gain

Written 22 December 2026, before any of these runs and after every earlier result. Post hoc. It does not enter the registered decision, and every outcome is reported. Two readers of the draft asked for it: the height and weather checks in the paper used earlier layouts and planners.

**Cases.** The 120 archived synthetic cases with the same module, weather and all-row score. To limit computing time, each case uses every fourth daylight hour from a seeded random start. The same hours serve every method and level, and the unperturbed contrasts are reported on those hours beside the full-year ones.

## A. Height error

Each row height gets an independent Gaussian error with standard deviation 1, 2 or 5 cm, one draw per case, the same draw scaled across levels. All methods plan on the wrong heights: slope-aware, iterative, our LP, Anderson LP, common angle, hybrid (its hourly switch included), nearest-row and all-row search. All are scored on the true heights.

## B. Old weather

The hybrid and the all-row search plan each hour with the clear-sky indices of the hour before, at the current sun position. The first hour of a day uses clear sky. The other methods do not use weather, so their schedules do not change. Scores use the true weather. One hour is far staler than an on-site sensor reading, so this is a severe case.

## C. Source of the gain

The all-row search is repeated with true inputs and two features removed, one at a time and together: the diffuse and ground-reflected light (it plans on direct light only, ties going to the angle that faces the sun), and the credit for tolerable shade (any shade counts as losing the whole beam of that row). Each schedule is scored by the unchanged all-row score.

## D. How often a farther row matters

For the slope-aware and the nearest-row schedules, the share of daylight hours in which a row beyond the nearest one adds shade to some row (more than 0.001 of its width), and the same with sun elevation above 5 degrees.

**Contrasts.** All-row search minus hybrid, Anderson LP, iterative and slope-aware, in percentage points of the slope-aware score with true inputs on the same hours. Medians and bootstrap follow PROTOCOL.md.

**Reading.** At each level the lead over a method *holds* if the 95% interval is above zero, is *lost* if it is below zero, and is *unclear* otherwise. No level is dropped.
