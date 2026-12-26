# Reflection at the glass

Written 26 December 2026, before the run and after every earlier result. Post hoc. Anderson, Riedel-Lyngskaer and Jensen (EU PVSEC 2026, 4BO.6.2) model the light that glass reflects at steep incidence and report that it drives much of the gain from partial-shade backtracking on flat ground. Our score leaves it out. This check asks whether the main contrasts survive when it is added.

**Score.** The archived full-year schedules of the 120 synthetic cases stay fixed. Direct light is multiplied by pvlib's physical incidence-angle modifier (`pvlib.iam.physical`, its default glass, n = 1.526) at the true angle of incidence. Isotropic sky light and ground-reflected light are multiplied by the matching hemispheric averages at each tilt (`pvlib.iam.marion_diffuse`). Shade, module response, weather and normalization stay as in PROTOCOL.md, and the slope-aware total is rescored too. No method plans with reflection.

**Contrasts.** All-row search minus slope-aware, iterative, Anderson LP, hybrid and two-row search, two-row minus nearest-row, and nearest-row minus hybrid. Medians, wins and bootstrap intervals follow PROTOCOL.md.

**Reading.** A lead holds if its interval is above zero. Every contrast is reported, whichever way it moves, and none enters the registered decision.
