# Two post hoc checks on the frozen 40 profiles

Written 22 December 2026, before either check was run and after the primary result was known. Both are post hoc. Neither enters the registered decision. Every outcome is reported, whichever way it falls.

## A. Iterative rolling-terrain backtracking

Method: `competitors.aj2024`, the row-by-row equations of Anderson and Jensen (2024), which matches the authors' published test cases. Inputs: the 120 archived synthetic cases, with the same hourly weather, module model and all-row score as the registered study. Contrasts, in percentage points of the slope-aware score: all-row search minus iterative, and hybrid minus iterative. Summary and bootstrap follow PROTOCOL.md.

## B. Motor speed

Weather: the 21st of each month at 10-minute steps, from `motion_study.weather_days`, for the same 40 profiles and three climates. Methods: slope-aware, our LP, common angle, hybrid, iterative, nearest-row search and all-row search, each planned at every step without a speed limit.

Each planned schedule then passes through one identical follower. A row starts each day at its first planned angle and moves toward the current target by at most the limit per step. Limits: none, 5, 2 and 1 degrees per minute (50, 20 and 10 degrees per step). The follower does not look ahead, so it favours no method by design. All schedules get the all-row score. The denominator is slope-aware under the same limit. Contrast: all-row search minus hybrid, with the same medians and bootstrap.

These are twelve sampled days with interpolated cloud, not a year, so levels are not comparable with the annual result. The comparison of interest is each limit against no limit.
