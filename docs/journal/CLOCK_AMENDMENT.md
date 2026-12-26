# Amendment: the PVGIS clock

Written 22 December 2026, before any corrected case was run. The first results had already been seen, so the corrected run is a correction of the registered test and not a fresh one.

## The error

`solar.pvgis_year` paired each hourly PVGIS record with the sun position at its time stamp. In our 42 cached PVGIS files the light belongs to a moment about 30 minutes later. pvlib's loader reads an "irradiance time offset" from the PVGIS header, and our loader dropped it.

Evidence, from the files alone:

- We looked for the shift that makes clear mornings and clear evenings equally bright. It has median 30.0 minutes over the 42 files, range 27.2 to 31.5.
- PVGIS documents this for its ERA5 source: records are labelled HH:00 but belong to HH:30 (https://joint-research-centre.ec.europa.eu/PVGIS/docs/reanalysis_en and the TMY pages). Our files did not keep the header, so we infer the source from the measured shift.
- The same test on the bundled Greensboro TMY3 file, which stores beam light independently, balances at 0 minutes. That file is not affected.
- With the wrong clock, Phoenix has 339 hours of beam light more than 20% above a clean clear sky.
- The beam values in the files equal (global - diffuse) / cos(zenith at the stamp), so they inherit the error. Beam was too strong in the morning and too weak in the evening.

Affected: 80 of the 120 synthetic cases (Phoenix, Seattle), all 160 plant sections, and every later check that used them.

## The correction

Add 30 minutes to every PVGIS stamp. Take the sun position there. Recompute beam light from global and diffuse horizontal light with `pvlib.irradiance.dni`, limited to 1.1 times the Ineichen clear sky and set to zero above 88 degrees zenith (the limit removes 0.1 to 0.2% of annual global light). Nothing else changes: same profiles, seeds, methods, scoring, bootstrap and decision rule.

## Reading

The registered rule is applied unchanged to the corrected 120 cases. The corrected numbers replace the old ones everywhere, whichever way they move. The paper says that the first run had this error, that the outcome was known when it was corrected, and gives the first primary estimate (0.17 pp) beside the corrected one. The old archives are kept in `journal-runs/*-oldclock`. All follow-up checks (iterative, motor, independent software, wrong inputs, second row) are rerun under their own committed designs and reading rules.

# Second amendment: mornings without beam light

Written 23 December 2026, after the corrected runs and the corrected old-weather result were seen, and before the old-weather rerun below.

The Phoenix and Seattle files hold no beam light in the early morning on any day (Seattle: until the sun is about 12 degrees up). Evenings and Greensboro do not show it. The likely cause is the PVGIS default that hides the sun behind the local terrain horizon. We cannot confirm this while PVGIS is offline.

An hour is called *blocked* if the sun is below 25 degrees and no record at the same UTC hour within 15 days has beam light. Leaving blocked hours out of the archived full-year schedules is reported as a sensitivity check. It does not restore the missing light, which needs new files.

The old-weather check copies the previous hour's indices, so it turned the last blocked hour into a false forecast of no beam on clear mornings. It is rerun with blocked hours removed before the indices are shifted; the first remaining hour of a day uses clear sky, as in the original design. Same sampled hours otherwise, same contrasts and reading rule. Both versions are reported.

# Third amendment: how much the exact offset matters

Written 23 December 2026, before running it. The 30 minutes are measured from the files (range 27.2 to 31.5) and not read from a header. For the 80 Phoenix and Seattle cases, the clock is set to 25 and to 35 minutes and every planner in the main comparisons is run again on every fourth daylight hour, beside 30 minutes on the same rule. Direct light is recomputed each time. All three offsets are reported. The conclusion is called insensitive to the offset if every contrast that is positive at 30 minutes keeps a 95% interval above zero at 25 and 35.
