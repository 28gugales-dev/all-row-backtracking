# Independent-simulator check against the published methods

Written 22 December 2026, before any of these schedules was scored this way. The results under the paper's own model, and the earlier independent check against the hybrid, were already known. Post hoc. It does not enter the registered decision, and every outcome is reported.

**Question.** The papers now lead with the gain over published methods. The first independent check (RADIANCE_DESIGN.md) covered only the hybrid. Does the all-row search still beat the published methods when other people's software computes the light and the power?

**Schedules.** The archived all-row, slope-aware and Anderson LP angles for all 120 synthetic cases, unchanged, and the iterative angles recomputed with `competitors.aj2024`, whose annual scores must match `posthoc_iterative.csv`.

**Light, power, geometry and scaling.** Exactly the code of `scripts/journal_radiance.py`, with the ground included.

**Hours.** All-row angles lie on a 1 degree grid and the others do not, so nearly every hour differs. From the hours in each case where the all-row angles differ from any of the three, we take every twentieth, from a seeded random start. The same hours serve all three contrasts.

**Estimate.** As before: the difference under the paper's model over all hours, plus the expanded sum of (new minus paper's model) over the sampled hours, divided by the archived slope-aware score. The plain expanded sum is also reported. Medians and bootstrap follow PROTOCOL.md.

**Contrasts.** All-row minus slope-aware, minus Anderson LP and minus iterative, each with PVMismatch power (main) and with light alone.

**Reading.** A lead is called supported if the lower end of its 95% interval is above zero. Case wins and the size relative to the paper's model are reported either way, including any loss.

**Not covered.** The same list as RADIANCE_DESIGN.md. The published methods were not designed for this module or for diffuse light, so this tests the size of the lead, not the reason for it.
