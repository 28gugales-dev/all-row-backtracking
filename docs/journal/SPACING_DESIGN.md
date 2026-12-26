# Row spacing and fresher weather

Written 23 December 2026, before either run and after every earlier result. Post hoc. Blind readers of both drafts asked for them. Every outcome is reported, and neither enters the registered decision.

**A. Spacing.** The 40 profiles are drawn again from the same seeds with axes 4.2, 5.25, 6 and 7.5 m apart (ground coverage 0.50, 0.40, 0.35 and 0.28). Collector width, module, weather and the all-row score stay the same. The generators scale wavelengths with the spacing and keep the steepest slope (rolling) or the height step relative to the spacing (rough), so slope classes keep their meaning. Every fourth daylight hour, start set by the seed. Slope-aware, Anderson LP, hybrid, nearest-row, two-row and all-row searches are planned again at each spacing.

Contrasts at each spacing: two-row minus nearest-row, all-row minus two-row, all-row minus hybrid, Anderson LP and slope-aware, in points of the slope-aware total at that spacing. Medians and bootstrap follow PROTOCOL.md.

Reading: the statement "check at least two rows" is supported at a spacing if the interval of two-row minus nearest-row is above zero there. If it fails at any spacing, the papers limit the statement to the spacings where it holds.

**B. Fresher weather.** The weather files are hourly, so a reading that is a fraction w of an hour old can only be approximated by a mix, w times the hour-old forecast plus 1 - w times the true hour. We use w = 0.25 and 0.5 beside 1. Hours without beam light in the file are left out as in CLOCK_AMENDMENT.md. The hybrid and the all-row search plan on the mix and are scored on the true weather. Interpolation smooths real cloud movement, so this is likely kinder than a true delay, and the papers must say so.

Contrasts: all-row search minus hybrid, Anderson LP and slope-aware. A lead holds if its interval is above zero.
