# All-row backtracking on uneven terrain

Code, protocol and results for a simulation study by Soham Gugale and Shritan Kommareddy. The question: on uneven ground, how much does a solar-tracker planner gain by counting shade from every row toward the sun, rather than only the nearest one?

All results are simulated. No field or laboratory measurement is included.

## Main result

Differences are percentage points of the annual effective irradiance under slope-aware backtracking. Each value is the median of 40 terrain profiles, after taking the median over three weather files.

| Comparison | Median | 95% bootstrap interval | Cases won | Status |
|---|---:|---|---:|---|
| All-row search − hybrid | 0.17 | 0.15 to 0.20 | 120 of 120 | Primary, planned |
| All-row search − slope-aware | 2.23 | 2.13 to 2.35 | 120 of 120 | Planned |
| All-row search − Anderson's LP | 0.61 | 0.58 to 0.63 | 120 of 120 | Planned |
| All-row search − iterative method | 0.60 | 0.58 to 0.68 | 120 of 120 | Post hoc |
| Two-row search − nearest-row search | 0.13 | 0.12 to 0.14 | 120 of 120 | Planned |
| All-row search − two-row search | 0.03 | 0.03 to 0.04 | 120 of 120 | Planned |
| Nearest-row search − hybrid | 0.00 | −0.01 to 0.04 | 69 of 120 | Planned |

The hybrid takes, each hour, the better of a linear program (LP) and the best single angle shared by all rows.

**These numbers replace the first release.** The first run paired the Phoenix, Seattle and plant weather with the sun position half an hour early. We found the error after seeing the results, corrected the clock and repeated every run with the same profiles and the same rule. The first primary estimate was also 0.17 (0.1654, now 0.1674). `CLOCK_AMENDMENT.md` gives the details, and `results/oldclock/` keeps the first results.

## Checks made after the main result

- **Independent software.** Rescored with Radiance and PVMismatch, the all-row search still wins all 120 cases against the hybrid and the three published methods. The second row is worth 0.09, all of it avoided circuit loss.
- **Reflection from the glass.** With a standard glass model the same four comparisons are won in every case. The lead over the hybrid is 0.24 and the second row is worth 0.11.
- **Row spacing.** The second row helps in every case at 4.2, 5.25, 6 and 7.5 m.
- **Old weather.** With readings half an hour old, approximated by mixing hourly records, the leads over the hybrid, Anderson's LP and slope-aware backtracking hold in every case. With readings a full hour old, the search falls behind Anderson's LP by a median of 0.29.
- **Slow motors.** On twelve sampled days the lead over the hybrid was 0.14 with no speed limit and at 5° per minute, −0.01 at 2° and −0.34 at 1°.

## What is here

| Path | Contents |
|---|---|
| `docs/journal/PROTOCOL.md` | The protocol, unchanged since before the run |
| `docs/journal/CLOCK_AMENDMENT.md` | The weather clock error, its correction and two follow-up checks |
| `docs/journal/*_DESIGN.md` | Designs of the post hoc checks |
| `docs/journal/results/` | Case totals, reports and summaries |
| `src/isefsim/` | Geometry, scoring and every planner |
| `scripts/` | Drivers for the study and the post hoc checks |
| `data/` | Weather files (PVGIS) and terrain sections (USGS) |
| Release v1.1 `reproduction.zip` | Hourly schedules for all 280 cases, with replay scripts |

The protocol was first recorded in a private repository on 21 December 2026, before the run. That time record cannot be checked from here. The protocol cites some internal notes that are not included.

## Check the results

```sh
uv sync
uv run pytest tests
uv run python docs/journal/results/recheck.py
```

`recheck.py` recomputes the primary estimate and interval in seconds. To rescore every saved schedule, download `reproduction.zip` from release v1.1 and follow its README.

To rerun the post hoc checks, copy the `journal-runs` folder from `reproduction.zip` here, install [satlib](https://github.com/kandersolar/satlib) at the revision given in the protocol, and run any of `scripts/journal_posthoc.py`, `journal_inputs.py run`, `journal_blocked.py`, `journal_offset.py`, `journal_spacing.py` or `journal_iam.py`. The last one takes about 90 seconds.

The independent-software check needs its own environment and the same `journal-runs` folder. It takes about 45 minutes on eight cores. Radiance samples light at random, so reruns differ slightly.

```sh
uv venv --python 3.12 .venv-radiance
uv pip install --python .venv-radiance/bin/python pyradiance==1.3.1 pvmismatch==4.1 pvlib==0.16.1 pandas scipy setuptools
.venv-radiance/bin/python scripts/journal_radiance.py 8
```

## Sources

Weather for Phoenix, Seattle and the plant sites comes from [PVGIS](https://joint-research-centre.ec.europa.eu/photovoltaic-geographical-information-system-pvgis_en). Greensboro uses the TMY3 file bundled with pvlib. Terrain comes from the USGS 3D Elevation Program. The iterative method's test cases come from Anderson and Jensen, [Zenodo 17536816](https://doi.org/10.5281/zenodo.17536816).

AI tools (Claude, Codex, Hermes and DeepSeek) assisted with code, analysis and drafting.
