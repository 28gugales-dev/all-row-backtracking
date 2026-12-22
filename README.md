# All-row backtracking on uneven terrain

Code, protocol and results for a simulation study by Soham Gugale and Shritan Kommareddy. The question: on uneven ground, how much does a solar-tracker planner gain by counting shade from every row toward the sun, rather than only the nearest one?

All results are simulated. No field or laboratory measurement is included.

## Main result

Differences are percentage points of the annual effective irradiance under slope-aware backtracking. Each value is the median of 40 terrain profiles, after taking the median over three weather files.

| Comparison | Median | 95% bootstrap interval | Cases won | Status |
|---|---:|---|---:|---|
| All-row search − hybrid | 0.1654 | 0.1500 to 0.1828 | 120 of 120 | Primary, planned |
| All-row search − Anderson's LP | 0.5705 | 0.5542 to 0.6307 | 120 of 120 | Planned |
| Nearest-row search − hybrid | −0.0275 | −0.0425 to −0.0060 | 60 of 120 | Planned |
| All-row search − iterative method | 0.6065 | 0.5600 to 0.6513 | 120 of 120 | Post hoc |

The hybrid takes, each hour, the better of a linear program (LP) and the best single angle shared by all rows.

Motor speed matters. On twelve sampled days, the gain over the hybrid was 0.1341 with no speed limit, 0.1221 at 5° per minute, −0.0133 at 2° and −0.3035 at 1°. This check is post hoc.

## What is here

| Path | Contents |
|---|---|
| `docs/journal/PROTOCOL.md` | The protocol, unchanged since before the run |
| `docs/journal/POSTHOC_DESIGN.md` | Design of the two post hoc checks |
| `docs/journal/results/` | Case totals, reports and summaries |
| `src/isefsim/` | Geometry, scoring and every planner |
| `scripts/` | Drivers for the study and the post hoc checks |
| `data/` | Weather files (PVGIS) and terrain sections (USGS) |
| Release `reproduction.zip` | Hourly schedules for all 280 cases, with replay scripts |

The protocol was first recorded in a private repository on 21 December 2026, before the run. That time record cannot be checked from here. The protocol cites some internal notes that are not included.

## Check the results

```sh
uv sync
uv run pytest tests/test_competitors.py tests/test_journal_core.py
uv run python docs/journal/results/recheck.py
```

`recheck.py` recomputes the primary estimate and interval in seconds. To rescore every saved schedule, download `reproduction.zip` from the release and follow its README.

To rerun the post hoc checks, copy the `journal-runs` folder from `reproduction.zip` here, install [satlib](https://github.com/kandersolar/satlib) at the revision given in the protocol, and run `uv run python scripts/journal_posthoc.py`.

## Sources

Weather for Phoenix, Seattle and the plant sites comes from [PVGIS](https://joint-research-centre.ec.europa.eu/photovoltaic-geographical-information-system-pvgis_en). Greensboro uses the TMY3 file bundled with pvlib. Terrain comes from the USGS 3D Elevation Program. The iterative method's test cases come from Anderson and Jensen, [Zenodo 17536816](https://doi.org/10.5281/zenodo.17536816).

AI tools (Claude, Codex, Hermes and DeepSeek) assisted with code, analysis and drafting.
