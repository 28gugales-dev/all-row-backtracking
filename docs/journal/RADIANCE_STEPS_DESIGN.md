# Independent-simulator check of the one-row and two-row steps

Written 22 December 2026, before any of these schedules was scored this way. The results under the paper's own model and the two earlier independent checks were already known. Post hoc. It does not enter the registered decision, and every outcome is reported.

**Question.** The papers now ask how many rows a planner must check. The earlier independent checks compared the all-row search with its rivals and never compared one row with two. Two blind readers asked for that comparison. Does the second row still pay when other people's software computes the light and the power?

**Schedules.** The archived hybrid, nearest-row (`reach1`), two-row (`reach2`) and all-row (`full`) angles for all 120 synthetic cases, unchanged.

**Contrasts.** Nearest-row minus hybrid, two-row minus nearest-row, and all-row minus two-row. The second is the main one.

**Light, power, geometry and scaling.** Exactly the code of `scripts/journal_radiance.py`, with the ground included.

**Hours.** Each contrast has its own sample, drawn from the hours in that case where its two schedules differ, from a seeded random start: every twentieth for the first contrast and every fifth for the other two, which differ in fewer hours and by less.

**Estimate.** As in RADIANCE_PUBLISHED_DESIGN.md: the difference under the paper's model over all hours, plus the expanded sum of (new minus paper's model) over the sampled hours, divided by the archived slope-aware score. The plain expanded sum is also reported. Medians and bootstrap follow PROTOCOL.md.

**Reading.** For the main contrast, "supported" if the lower end of its 95% interval with PVMismatch power is above zero, "reversed" if the upper end is below zero, "unclear" otherwise. The same words are used for the other two contrasts. The size is compared with the paper's model either way.
