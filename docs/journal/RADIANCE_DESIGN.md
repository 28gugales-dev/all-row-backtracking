# Independent-simulator check: Radiance light, PVMismatch power

Written 22 December 2026, after the primary result was known and before any archived schedule was scored this way. Post hoc. It does not enter the registered decision, and every outcome is reported.

**Question.** Does the all-row search still beat the hybrid when other people's software computes the light and the power?

**Schedules.** The archived all-row and hybrid angles for all 120 synthetic cases, unchanged. Neither was planned with these tools.

**Light.** Radiance (pyradiance 1.3.1), with the sun and Perez sky from `gendaylit`, two ambient bounces and 1,000 ambient divisions. Ten thin collectors 2.1 m wide and 100 m long, axes 1.5 m above ground, ground reflectance 0.2, collector reflectance 0.05. The ground runs straight between the points below neighbouring axes and level for 300 m beyond the end rows. It can block sun and sky. Sensors sit at mid-length: 96 across each row for direct light and 24, one per cell row, for diffuse light.

**Power.** PVMismatch 4.1 with its default cell. Each row is one half-cut portrait module: two 72-cell halves in parallel, three bypass diodes each. Power is scaled so uniform 1,000 W/m2 gives 1,000.

**Hours.** Where both schedules hold the same angles the difference is zero in any simulator. From the other hours of each case we take every tenth, from a seeded random start.

**Estimate.** Annual difference = difference under the paper's model over all hours, plus the expanded sum of (new minus paper's model) over sampled hours. Divide by the archived slope-aware score, so units match the paper. The plain expanded sum is also reported. Medians and bootstrap follow PROTOCOL.md.

**Primary contrast.** All-row minus hybrid, ground included, PVMismatch power.

**Secondary.** The same without ground; total light with no electrical loss; and the paper's rule applied separately to each half using Radiance light.

**Not covered.** Real hardware, row ends, posts and torque tubes, terrain that varies along the axis, module temperature, and replanning under the new model.
