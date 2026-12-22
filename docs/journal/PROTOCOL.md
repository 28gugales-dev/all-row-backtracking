# Full-program replication at 2.1 m

**Prospective protocol prepared 21 December 2026, before generation of the reserved profiles.** This file alone establishes no public priority. Before using the synthetic `run` command, deposit this protocol, the drivers, tests, solver source, lockfile and both `check` manifests with an independent timestamp. Preserve the identifier and any later amendments. No public deposit or commit was made in this preparation step. Development comparisons, including the old full-program runs and the feasibility checks in REFEREE.md and LP_FIDELITY.md, informed this design. The new target is a paired simulation result conditional on a specified model and three fixed weather years.

## Population and design

All fields have ten independently rotated north–south horizontal rows on 6 m horizontal pitch, 2.1 m collector width (GCR 0.35), zero offset and ±60° stops. The “2p” filename denotes the requested 2.1 m rerun. The electrical proxy remains 1P portrait half-cut. Use known heights, perfect contemporaneous irradiance, no motion costs or temporal constraints.

The primary population is an equal mixture of the following four generators. Use ten independent pseudorandom profiles per class with these inclusive integer seed ranges, in ascending order.

| Class | Function in terrain.py and argument | Direct seeds |
|---|---|---|
| rolling3 | sinusoid, max_slope_deg 3 | 913742600–913742609 |
| rolling8 | sinusoid, max_slope_deg 8 | 913742610–913742619 |
| rolling15 | sinusoid, max_slope_deg 15 | 913742620–913742629 |
| bumps | as_built_roughness, rms_dh_over_pitch 0.01 | 913742630–913742639 |

Pass the raw integer directly as rng, with all other generator defaults (three sinusoids or detrended correlated roughness). No secondary seed conversion, rescaling a shared shape across classes, screening, rejection or substitution. The ranges were reserved for this experiment and absent from the checked prior study code, documentation and results. Unrecorded private use cannot be ruled out. Recreate each identical geometry for Greensboro NC (pvlib 723170TYA.CSV TMY3), Phoenix AZ (33.45, −112.07) and Seattle WA (47.61, −122.33), giving 40 units and 120 cases. The latter two use the cached PVGIS TMY files named for each city. Weather is fixed and shared.

**Previously seen plants.** The 40 US plant locations and their sections have already been studied. This is a descriptive reanalysis with the same methods, separate from the new synthetic test. Use data/real_sites_1p.csv, every case_id, increasing row, recorded u_m and mean-centred z_m, and data/pvgis_site<ID>.csv at the recorded latitude and longitude. These are hypothetical lidar-based cross-sections at centroids, without as-built or metered validation. Complete transect 0 (60 m south) at all plants first. The prespecified extension includes transects 0–3, 160 cases total, reusing the first 40. Give each plant one vote via the median across its included sections. Keep both analyses separate and never select the more favourable one.

## Common scoring and frozen methods

Use solar.tmy_year with mid-hour TMY3 times moved to 2024 and solar.pvgis_year with cached sample times moved to 2023. Keep apparent zenith <90°, including zero DNI. Every retained record represents **one hour**, even after a long gap. Multiply the sum of instantaneous row powers by 1 h. No first-gap, elapsed-gap, annualization or missing-night weighting. Record the actual time vector and sample count. Use the same rows and times for every method within a case.

Score every returned schedule using shading.shaded_fraction_exact with no reach limit, isotropic front POA, albedo 0.2, unmasked sky and ground, and shading.beam_multiplier with 1p_halfcut on beam alone. E is the sum over ten rows of annual effective irradiance in Wh/m² per row. Each row has equal area. The proxy treats the shaded fraction as an edge band. No claim about independent electrical validation, coupled strings, AC generation, field operation or economic benefit follows.

* **Full** calls optimal.rowchain_dp_exact with reach 2, refine true, a 1° grid from −60° through +60° and eps zero. This retains the full adaptive algorithm and removes the historical nonlexicographic penalty. Where needed it selects the stronger internal chain under all-row shading and applies up to 20 coordinate sweeps. See THEORY.md for limitations.
* **Matched ablations** run the same interval solver with reach 1 and 2, refine false, identical grid and zero penalty on every case. All schedules receive all-row scores. Report reach-one minus hybrid, reach-two minus reach-one, and full minus reach-two. The last increment includes start selection and polishing. Do not infer additive median shares or isolate a causal effect of reach from unmatched models.
* **Slope-aware** uses baselines.slope_aware with the single least-squares field slope. Its energy is the denominator.
* **Repository LP** uses lp.solve_step at all 361 signed PSZA nodes −90° to +90° by 0.5°, zero cap, independent rows and spatial tie resolution. Require every node. Use linear angle interpolation at the actual PSZA. The underlying solver can revert to a primary solution on a failed tie solve.
* **Author LP** uses Kevin Anderson's [satlib backtrack_lp2d](https://github.com/kandersolar/satlib/blob/cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6/src/satlib/backtracking/linearprogramming.py), revision `cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6`, with the same nodes, cap, limits, gang size one, default SciPy solver and interpolation. Pass west-positive ψ unchanged, x = −u reversed and y = z reversed, then reverse output columns. The implementation uses retained-row weights and smooths widths over the backtracking periods. The two LPs can differ on horizon exclusions and ties. Interpolation need not preserve zero shade. See LP_FIDELITY.md and [Anderson, Jensen and Riley, IEEE JPV 16, 291–298](https://doi.org/10.1109/JPHOTOV.2025.3645781). This comparison does not reproduce the article's original simulations. External dependency, © 2026 Kevin Anderson, [BSD 3-Clause](https://github.com/kandersolar/satlib/blob/cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6/LICENSE). No satlib code is redistributed here. Retain the upstream licence, notices and disclaimer with any copies. No endorsement implied.
* **Matched hybrid** compares the repository LP schedule with the best single common rotation at each instant. Enumerate all 121 uniform angles using the very same all-row half-cut objective. Equal projected widths W make the nearest sunward centre on each side sufficient. For distances a,b, use min(W, max(W−a,0)+max(W−b,0)), assigning equal centres to one side and missing distances infinity. More distant intervals on each side add no length. Check the selected score against the general union routine. Choose uniform only on strict improvement, else repository LP. Archive both candidates and the selected schedule. No tuning or switching between LP implementations.

## Estimand, test and decision

For each pair A,B form the unrounded case difference in gain, in percentage points,

    d = 100 (E_A − E_B) / E_slope_aware.

The **sole primary contrast** is full minus matched hybrid. For every base profile take the median of its three paired differences, then take the median of those 40 numbers. Use the midpoint of the central two for even sizes. For each of 10,000 replicates draw ten whole profile summaries with replacement independently within each class, concatenate and take the median. Use NumPy default_rng(60621) reset per contrast, classes and units sorted, one (10000,10) choice array per class. Use the linear 2.5th and 97.5th percentiles. **Pass exactly when the lower 95% bootstrap endpoint exceeds zero** before rounding. Report all outcomes including failures and strict case and unit wins (ties count as no win).

Additionally report the exact one-sided Wilcoxon signed-rank test for positive shift on the 40 summaries. Drop exact zeros, midrank tied absolute values, double ranks to integers and count all sign assignments by subset-sum recursion. Report W+, nonzero n and the inclusive upper tail (p = 1 if all zero). Exactness requires independent equiprobable signs conditional on magnitudes under the symmetric zero null. This is a different assumption from testing a median alone. The p-value is supporting evidence, with no additional decision gate. This is a new full-program test, separate from historical H2.

Secondary comparisons are full minus each LP separately. Also report full minus slope-aware and the matched increments. Use the same paired calculation, with no multiplicity-adjusted discovery claims. For the separate plant reports resample 40 plants with replacement as one stratum using the same bootstrap and signed-rank procedure on plant summaries. Shared weather, spatial dependence and model uncertainty limit interpretation. No plant pass criterion.

## Execution and integrity

From the worktree root, use a clean checkout of the external dependency. The driver verifies SHA-256 of the LP and degree helper. The preparation smoke tests used these two unchanged files and the licence in a temporary directory. The full checkout is the portable setup.

```sh
SAT=$(mktemp -d)/satlib
git clone https://github.com/kandersolar/satlib.git "$SAT"
git -C "$SAT" checkout --detach cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6
export PYTHONPATH="src:$SAT/src"
uv run --no-env-file --locked python -m pytest -q -o junit_family=legacy --junitxml=/tmp/jpv-tests.xml tests/test_journal_core.py
uv run --no-env-file --locked python scripts/journal_replication.py check
uv run --no-env-file --locked python scripts/journal_real_2p.py check
uv run --no-env-file --locked python scripts/journal_replication.py smoke --workers 4
uv run --no-env-file --locked python scripts/journal_replication.py benchmark --workers 6
```

The check commands emit the design and input hashes without instantiating profiles. Smoke uses only 831970–831973 with 160 systematic daylight samples apiece. Benchmark uses only 831980–831985, one full year per case. Both use fresh temporary directories and produce no inferential report. Use a single driver at a time. After registration, run or resume with

```sh
uv run --no-env-file --locked python scripts/journal_replication.py run --workers 6
uv run --no-env-file --locked python scripts/journal_real_2p.py run --workers 6
uv run --no-env-file --locked python scripts/journal_real_2p.py all --workers 6
```

The plant `all` command enforces the first stage even when called directly. Use `report` instead of `run` to reconstruct reports from complete checkpoints. For this worktree the tested offline equivalent of `uv run --no-env-file --locked python` is `uv run --no-cache --no-env-file --no-project --python ../../../.venv/bin/python --offline python -B` with the same PYTHONPATH. Preserve the exact environment versions in manifest.json.

Only journal-runs/replication and journal-runs/plants hold study output. The drivers write a manifest, per-case NPZ with all angles, geometry, hourly weight, retained timestamps and weather, then atomic JSON completion records with archive hash, E, solver counters, seconds and process peak RSS. Reports contain case energies, unit contrasts and summary JSON. Peak RSS is cumulative within a reused worker. Refinement counts do not diagnose sweep exhaustion. Use one invocation per output directory at a time. Interrupted cases without completion records restart from scratch, completed pairs are checked on resume. A manifest mismatch or invalid checkpoint requires investigation. Preserve the old directory separately before a clean restart. Do not drop failures, replace seeds, impute missing scores, stop early for results or pool different manifests. No primary inference until all 120 cases are complete. Document deviations and any change to the frozen analysis.

## Planning benchmark only

Six independent throwaway cases ran concurrently on the preparation machine (Apple silicon, Python 3.14, NumPy 2.5.4, SciPy 1.18.1, pandas 3.1.0, pvlib 0.16.1). Times include both ablations, all comparators, scoring and case archives. No reserved profiles or plant outcomes were used to estimate cost.

| Seed | Class | Climate | Seconds | Peak worker MiB |
|---|---|---|---:|---:|
| 831980 | rolling3 | Greensboro | 205.45 | 311.0 |
| 831981 | rolling8 | Phoenix | 204.22 | 309.5 |
| 831982 | rolling15 | Seattle | 114.37 | 314.6 |
| 831983 | bumps | Greensboro | 205.59 | 310.4 |
| 831984 | rolling15 | Phoenix | 198.09 | 314.8 |
| 831985 | rolling8 | Seattle | 106.17 | 311.5 |

Elapsed batch time was 209.1 s. At 172.3 s mean per case, ideal six-worker throughput gives 57.4 min for 120 synthetic cases, 19.1 min for 40 first sections, or 76.6 min for all 160 sections including the first 40. Allow additional time for uneven loads and sustained resource contention. Plant timing is extrapolated from synthetic profiles and may differ substantially. The sum of six worker peaks is about 1.83 GiB, excluding the parent. This is a planning figure, not simultaneous resident or unique memory.
