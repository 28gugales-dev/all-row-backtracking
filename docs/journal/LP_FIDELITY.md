# LP fidelity audit

21 December 2026 · worktree at `8645b7f` with the existing edits in `paper/main.tex` · independent, post hoc analysis

## Verdict

**The energy ranking survives a direct comparison with Kevin Anderson's public implementation. The headline LP is a variant.** The repository gets the unganged width optimization right on the tested feasible geometries. It changes the treatment of low-sun rows and replaces the published curve smoothing with spatial evenness in the main runs. The two methods can command very different angles. The difference matters much more for travel than for annual simulated energy.

| Half-cut, isotropic, all-row scoring | Synthetic grid | Lidar terrain |
|---|---:|---:|
| Cases / independent clusters used for resampling | 72 / 8 | 160 / 40 |
| Median gain over field-plane slope-aware, repo LP | 1.9052% | 1.0788% |
| Same, Anderson's `satlib` | 1.9214% | 1.0799% |
| Paired change, satlib minus repo, median [min, max] pp | +0.0096 [−0.0502, +0.1888] | +0.0028 [−0.0401, +0.0240] |
| Cases where satlib scores higher | 70/72 | 146/160 |
| Full DP minus repo LP, paired median pp | +0.8551 | +0.6215 |
| **Full DP minus satlib, paired median pp** | **+0.7683** | **+0.6185** |
| 95% cluster bootstrap interval for that median, pp | [0.6571, 0.9198] | [0.5614, 0.6603] |
| Smallest full DP advantage over satlib, pp | +0.4233 | +0.3259 |
| Full DP wins over satlib | 72/72 | 160/160 |
| Chain core minus satlib, median pp and wins | +0.4713, 72/72 | +0.2981, 158/160 |

Use **+0.77 and +0.62 pp** when referring to this comparison with author code. Keep **+0.86 and +0.62 pp** explicitly tied to the original repository variant. The shift in the synthetic median edge is about 0.087 pp even though the median LP improvement is only 0.010 pp. Medians of paired differences do not distribute over subtraction. Each edge here is the median of `100 (E_DP − E_LP) / E_slope-aware` computed within case. No author-code comparison here was pre-registered.

**Correct the attribution.** The [published paper, pp. 291–298](https://www.researchgate.net/publication/399470678_A_Linear_Programming_Approach_to_Backtracking_for_Single-Axis_Trackers_on_Rolling_Terrain) lists Kevin S. Anderson and Daniel M. Riley at Sandia National Laboratories and Adam R. Jensen at the Technical University of Denmark. Use “Anderson et al.” throughout. The draft's NREL attribution and “J. Riley” in `anderson2026lp` are incorrect. The [journal DOI](https://doi.org/10.1109/JPHOTOV.2025.3645781), volume, issue, year and pages are correct. The older NREL slope-aware report is a separate work.

## Public evidence and scope

- The journal text above is the formulation reference. `docs/sources.md` lists the [2025 TechRxiv v1 preprint](https://d197for5662m48.cloudfront.net/documents/publicationstatus/277511/preprint_pdf/3a3f856dcc3863ac32097d0b4ca953b3.pdf). I used the public copy. Equation numbering and the Fig. 5 setup changed. In particular, the final paper supplies a width missing in v1.
- **Public author code exists.** [Kevin Anderson's satlib, pinned LP source](https://github.com/kandersolar/satlib/blob/cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6/src/satlib/backtracking/linearprogramming.py#L280-L365) exports `backtrack_lp2d` and cites the exact DOI. The repository is public. I ran this implementation locally. I could not establish that this commit generated the journal's figures or that every choice in it matches the original study.
- Public searches covered pvlib, NREL/NatLabRockies, Sandia, author repositories, IEEE, DTU and Zenodo. [pvlib tracking](https://github.com/pvlib/pvlib-python/blob/main/pvlib/tracking.py) and [shading](https://github.com/pvlib/pvlib-python/blob/main/pvlib/shading.py) provide relevant primitives. I found no equivalent LP reference there or in the lab repositories. The [2024 Zenodo appendix](https://zenodo.org/records/10787366) tests a different paper. In satlib I found the function and [API listing](https://github.com/kandersolar/satlib/blob/cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6/docs/sphinx/source/reference.rst), no matching Fig. 5 inputs or LP output fixture. No such supplement was apparent in the accessible text or indexed records. Direct inspection of the [IEEE attachment interface](https://ieeexplore.ieee.org/abstract/document/11327451) was unavailable. Absence of a supplement remains unverified.

## Formulation, in journal order

References in the middle column are lines in [src/isefsim/lp.py](../../src/isefsim/lp.py). The right column compares the [pinned satlib file](https://github.com/kandersolar/satlib/blob/cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6/src/satlib/backtracking/linearprogramming.py). Let ψ be projected solar zenith, ℓ collector width, L the positive rotation limit, M(t) the surviving rows, N all rows and f* the allowed shaded fraction. Angles are in degrees.

| Journal | Repository | Author code and implications |
|---|---|---|
| §II, Fig. 3, Eqs. 1–4. LP in a tracker cross-section, common along-axis slope, zero axis offset. | `terrain.Field` stores increasing westward u, height z, common ℓ. `solar.psza` uses horizontal north–south axes, azimuth 180°, apparent zenith, west positive. General tilt/azimuth outside this study. SciPy minimizes with non-strict inequalities and bounds including zero. | Same 2D restriction. Zero is necessary for edge-on rows despite the generic strict positivity in Eq. 4. For the comparison I pass increasing eastward x = −u reversed, y = z reversed, retain west-positive ψ, then reverse output columns. This puts the western shading row first for positive ψ. |
| Eq. 5. Wᵢ = ℓ cos(θᵢ − ψ). | Lines 32–58, 65–66. Continuous projected widths in metres. No rotation grid inside the LP. | Same. A proxy for unshaded direct interception. The in-plane projection factor and DNI are common at a given instant. Width omits actual shading loss, sky, ground, wiring and motion cost. |
| §II-B, Eq. 6. Remove the rear of the pair with greatest angular separation above 90°, recompute across gaps, retain equality. | 17–29. For east a and west c, β = atan2(zₐ − z꜀, u꜀ − uₐ). Drop c for ψ < 0, a otherwise. First maximum breaks ties. | 14–44, 333–356. Same slope after axis reversal. Morning is mirrored. Scan order can differ on ties. **Zero mask disagreements** over 8,664 synthetic and 57,760 lidar field/grid nodes checked, including endpoints. This is a horizon rule, not a general physical feasibility proof. |
| Eqs. 7–9, 15. Maximize unit-weight sum of widths over rows and times. Eq. 9 indexes N. Eq. 15 suppresses time. Eq. 18 later sums M. | 38–58. Each time separately, minimize −ΣW over **all N**, including dropped rows. Time-major versus row-major stacking is immaterial. Independent times give the same primary maximum as one stacked solve with those weights. | 201–237. Uses the feasibility mask as weights and totals **M only**. This resolves an ambiguity in print. Counting all N on the right of Eq. 18 but only M on the left can be infeasible. Repo dropped rows lose their shade constraints but still maximize W, usually hitting their upper bounds. In satlib they can trade width for smoothness. |
| Eqs. 10–11. For successive feasible rows, shading s and rear r, ½Wₛ + (½ − f*)Wᵣ ≤ B. B = Δu cos(ψ − β)/cos β. | 41–51. Exactly this, with s = c for ψ > 0, a otherwise. B = Δu cos ψ − Δz sin ψ for west-minus-east differences. Skips deleted rows and links the next survivors. At zero the code uses the negative branch, unlike printed ≥0. This has no effect for f* = 0 or these spacious noon layouts. | 57–103. Equivalent sine form. **Extra detail** in the positive half-day loop, j must be feasible but i is never checked. A removed i with a later feasible j can still enter a constraint. The repo requires both endpoints feasible, closer to the prose. Do not assume all constraints match after deletions. |
| Eqs. 12–13. Rotation limits. | 32–35, 53–55. Lower bound = min of the two nonnegative-clipped ℓ cos(ψ ± L) values. Upper = ℓ for abs(ψ) ≤ L and ℓ cos(abs(ψ) − L) otherwise. Applied to every row. | 47–54. Same, including equality by continuity. ±60° is a common example in the article and the shared study limit. The precise setting for the authors' Fig. 5 is unknown. Neither LP applies slew or stow constraints here. |
| Eq. 14. Equal widths within a gang, including infeasible members. | No gang support. Rows independently driven. | 106–131, 207–223. Supports equal-sized gangs. Default gang size one used here, so no missing constraint for these cases. |
| Eqs. 16–17. Minimize Σδ with δ ≥ abs(Wᵢ,ₜ₋₁ − 2Wᵢ,ₜ + Wᵢ,ₜ₊₁). | 92–122, `lp_backtracking` only. Two non-strict inequalities per interior sample, all rows. No elapsed-time scaling. **Absent in headline lookup**. | 145–198, 239–263. All trackers, interior samples, both signs. The final article's reference to excluding end trackers is ambiguous given the time stencil. Author code excludes end times. Both implementations use closed inequalities despite the printed strict sign. Smoothness is in W, not θ or actuator travel. |
| Eq. 18. Hold at least 0.999999 of the first optimum, summed over the problem. | 61–62, 79–83, 104–114. A floor **per instant** of best − 10⁻⁹ max(1, best), over N. Different feasible set and tolerance. | 133–143, 234–261. One 0.999999 floor on M per solved half-day. Width can be redistributed within the aggregate tolerance. Solver tolerances also apply. |
| Eq. 19. θ = ψ − sign(ψ) acos(W/ℓ). | 65–66. Same backtracking branch, clip W into [0, ℓ]. At ψ = 0 returns zero. | 266–275. Small overshoots above ℓ snapped to ℓ. Midday outside optimization is clipped true tracking. No inverse-branch search. |
| §II-E, Eqs. 20–21. Optional separation of morning and evening and omission of central tracking region. | No such split. `lp_backtracking` couples consecutive supplied indices, including across night gaps. `solve_step` treats each point alone. | 333–364. Uses extreme slopes and first pitch in the two cutoff formulas, solves each outer span, mirrors morning, fills center by clipped true tracking. Assumes even pitch for the cutoff. All annual comparison fields passed an even-spacing check. Unequal pitch is supported by the repo constraints but not validated against that shortcut. |
| §II-E, Fig. 6. A PSZA lookup with optional interpolation is suggested. | 125–137. 361 nodes −90° to +90° every 0.5°, **independent `solve_step` calls**, linear interpolation of angles. A failed first solve is skipped. Interior holes are bridged, endpoints clamped, despite the nearest-point docstring. No post-interpolation feasibility check. | The suggested span matches. Timing Fig. 6 uses 359 interior nodes. satlib accepts a vector and returns angles. I applied the same interpolation to both methods. The authors' actual deployment, interpolation and Fig. 5 grid are unknown. All 361 primary nodes solved on each comparison field. |
| §III-C. Degeneracy, HiGHS dual simplex and interior point, SciPy 1.12. | 69–89, 115–122. `highs` automatic. `solve_step` minimizes Σabs(Wᵢ − Wᵢ₊₁) across physical neighbors at the width floor. The sequence solver adds that criterion **after** minimizing temporal roughness, with analogous 10⁻⁹ slack. | No such spatial criterion in the article or satlib. Different optimal widths may give different diffuse gains and travel. Failed spatial solves revert to a primary solution or the temporal result. Temporal failure raises. Short sequences (T < 3) or a single row use `solve_step`. Silent secondary fallbacks were not instrumented. |

At zero cap, when every row survives and the LP is feasible, the ordered projected centers are separated by at least the sum of adjacent half-widths. Consecutive nonoverlap implies nonoverlap for **every** pair. A farther panel cannot independently defeat that argument. When rows are deleted, it holds only for the retained subsequence at solved nodes. In the panels-only evaluator a deleted row still casts and receives shade. A failed horizon test also does not prove that every mechanically allowed arrangement shades a panel. Edge-on widths can even vanish at low sun. With positive cap the pair inequality allows overlap and is not a general union-of-shadows constraint.

## Independent optimum and shade check

[vertices.py](lpcheck/vertices.py) uses seed 41706, 100 independent fields of 3–5 rows, uneven pitches uniform over 2.4–4.3 m, independent grades uniform over ±14°, width uniform over 0.95–1.55 m and rotating limits of 45°, 60° and 75°. Five PSZAs per field cover both signs at 66–75° and 82–89.9° plus one within ±40°. The ordered five-point sequence is a numerical stress test, not a meteorological day.

The oracle calls neither the repo's matrix builders nor a second HiGHS solve. It projects centers along a transverse unit vector, orders from sun to rear and keeps running records. A center behind a previous larger projection must eventually be dropped, while a record cannot be dropped. It builds bounds from attainable angular errors, then intersects **every full-rank set of n active constraints** by dense linear solves, filters against all inequalities (10⁻¹⁰ m tolerance), and takes the largest vertex sum. A feasible bounded linear objective attains its maximum at a vertex. Dropped rows still count in this oracle because the target is the repository's stated primary problem.

From returned angles it projects both endpoints of each physical segment, checks the mechanical range and front-facing branch, recovers widths, and measures actual overlap for every pair, independently of `shading.py`. Errors below are maxima in metres. A positive overlap count uses >10⁻⁷ m. Each case is one field at one PSZA.

| Solver, cap | Rows retained | Cases | Absolute sum error | Constraint excess | Largest overlap | Cases with overlap |
|---|---|---:|---:|---:|---:|---:|
| Step, 0 | all | 358 | 6.03e−9 | 3.78e−15 | 1.78e−15 | 0 |
| Sequence, 0 | all | 358 | 7.74e−9 | 3.78e−15 | 8.89e−16 | 0 |
| Step, 0 | subset | 142 | 6.28e−9 | 1.42e−15 | 1.362 | 142 |
| Sequence, 0 | subset | 142 | 6.28e−9 | 1.58e−9 | 1.362 | 142 |
| Step, 0.2 | all | 358 | 6.71e−9 | 3.78e−15 | 0.307 | 213 |
| Step, 0.2 | subset | 142 | 6.83e−9 | 2.03e−15 | 1.423 | 142 |

**All 1,500 returned row vectors passed** the 10⁻⁶ m optimum and 10⁻⁷ m constraint thresholds and the angle checks. Every field contributed at least three no-deletion cases. The zero-cap solutions were shade-free to roundoff in all 358 such cases for both solvers. All 142 deletion cases had physical overlap even at zero cap. This is evidence for the primary optimum only. I did not enumerate the multi-time smoothness or spatial tie-break optimum. No claim extends to arbitrary geometry, the interpolated table or maximal electrical yield.

### What the original tests establish

I ran `pytest -p no:cacheprovider -q tests/test_core.py -k lp_` with the worktree source. All 14 selected tests passed. The flat assertion allows 10⁻³ degrees, the five rolling seeds test adjacent pvlib shade only where every pair has abs(ψ − β) < 80°, five compare width to one feasible slope-aware schedule, and three compare roughness and sums against the same first-stage implementation. The brute-force DP tests target a different optimizer. The geometry ray and published 2024 cases test the scorer. None certifies the headline lookup.

On the clear day from `scripts/paper_numbers.py`, the sequence solver agrees with pvlib flat backtracking to 8.19×10⁻⁷ degrees, consistent with `results/paper_numbers.txt`. The lookup differs by up to **1.410°**. At 23:40 UTC on that day, ψ = 70.39618°, the flat lookup gives 53.98712° versus 53.85442° from a direct solve and pvlib. The maximum panel shade fraction is 0.000685. This is a concrete counterexample to an unconditional shade-free lookup claim.

## Could the comparison handicap the LP?

### Matched annual comparison

I used `scripts/full_dp_check.py` and `masking_check.load` as the definitions of the headline cases, with `full_study.field`, `data/real_sites.csv`, bundled Greensboro TMY3 and cached PVGIS years. The 24 synthetic fields are repeated in three climates, the 160 lidar sections come from four transects at each of 40 plants. Both LPs use the same 1.05 m collectors, ±60° limits, no gangs, zero cap and linear angle interpolation. The full and chain DP gains are **stored** values from `results/full_dp_check.csv`. I recomputed slope-aware and both LP schedules and their scores, without rerunning the expensive DP. Repo LP gains agreed with that file to <4×10⁻¹³ pp on all 232 cases. This checks the gain pairing, not raw time-series provenance for every historical run.

For speed [smooth.py](lpcheck/smooth.py) computes the identical all-sunward-panel union by sorting clipped intervals and taking prefix maxima. [author.py](lpcheck/author.py) checks against `shaded_fraction_exact` on every 43rd sample for satlib. The match to stored repo scores is a second check. [confirm.py](lpcheck/confirm.py) uses `shading.energy` and `robust_stats.cluster_ci` with 10,000 whole-cluster resamples, seed 0, following the full-study analysis. The intervals reflect resampling these cases, with only eight synthetic clusters. They do not measure physical model error.

### Grid, smoothing, solver, limits and cap

The following synthetic checks change the LP side only. Δ is the paired gain change from the original repo LP in pp. The last column compares against stored full DP. All variants lost to full DP in all 72 cases.

| Schedule | Median Δ [range] | Median full DP edge, pp |
|---|---:|---:|
| Repo spatial lookup at 0.25° | +0.0097 [+0.0045, +0.0437] | 0.833 |
| Repo spatial lookup at ±75° | −0.0029 [−0.0879, +0.1808] | 0.836 |
| Repo spatial lookup at f* = 0.5 | −1.8916 [−3.7868, −0.6965] | 2.587 |
| Joint 0.5° grid, temporal only, aggregate 0.999999 floor, all N | +0.0027 [−0.0392, +0.2806] | 0.820 |
| Same but omit end trackers from roughness | +0.0030 [−0.0433, +0.2799] | 0.826 |
| Same as all N but maximize and floor only M, smooth all trackers | +0.0099 [−0.0504, +0.1889] | 0.768 |
| satlib at 0.5°, 359 interior nodes, endpoint clamp | +0.0114 [−0.0506, +0.1884] | 0.768 |
| satlib at 0.25°, 721 nodes | +0.0141 [−0.0404, +0.1951] | 0.763 |

The joint-grid variants in [smooth.py](lpcheck/smooth.py) use repo survivor pairs and one unsplit grid. They bracket readings of Eqs. 16–18. They change multiple details together. Comparing M with N under otherwise identical smoothing isolates the row weights. On lidar the all-N and M-only variants give full edges of 0.620 and 0.618 pp respectively. On the synthetic grid, specifying `highs-ipm` in satlib changed gain versus its default by median +0.00013 pp (range −0.0022 to +0.0106), full edge 0.7682 pp. The repo LP is continuous in rotation at each node. The DP's 1° rotation grid and its convergence checks are separate from this PSZA grid.

The original limits are symmetric across methods. Relaxing just the LP is a sensitivity test, not a matched hardware comparison. In `full_study.csv` the four exact-scored half-cut LP median gains were +1.905%, −1.025%, −0.923% and −0.678% at caps 0, 0.05, 0.1 and 0.2. Even choosing the best of those **per case** adds zero here. The tuning favors the LP on the development grid. `paper_tables.py` selects by median, `robust_stats.py` fixes 0 for both module types and 0.2 for linear. The separate `gain_source.py` sweep also includes 0.3. An optimized continuous or time-varying cap remains untested.

### Low sun, night and travel

- In the synthetic lookup the median share of daylight instants failing at least one horizon test was 6.75% (0.79–22.30%). At those instants the paired satlib energy change contributed a median +0.0070 pp and as much as +0.1765 pp to annual gain. At other instants the median contribution was +0.0027 pp. On lidar the corresponding medians were +0.00008 and +0.00221 pp. Subgroup medians need not add. Maximum absolute angle discrepancies at grid nodes reached 74° synthetic and 66° lidar, even 31.5° and 32.8° when every row survived. Different optimal allocations can have the same total width.
- On **all-survivor** synthetic daylight instants the repo lookup still shaded some row by >10⁻⁶ of its extent on a median 30.15% of steps. Only 0.412% exceeded 1/24 (case maximum 8.23%). The corresponding satlib lookup incidence at 10⁻⁶ was 30.13% synthetic and 26.91% lidar. This is a sensitive any-row metric. At all-survivor satlib **nodes**, maximum adjacent clearance violation was below 10⁻⁷ m across both sets. Linear interpolation in θ need not preserve the nonlinear projection, particularly across a horizon or branch change.
- `solar.py` removes apparent zenith ≥90° before scoring. There is no nighttime energy credit, stow or overnight motion model. Daylight with little or zero DNI stays in the score. The LP still tracks geometrically while DP can exploit diffuse light. In `baseline_check.py`, “lp_exact” calls `lp_backtracking` on the **whole filtered year**, so second differences cross nights. The Albuquerque UTC-day reproduction also contains a 12 h 10 min gap. Equal sample weights across gaps can change tie selection. The main lookup has no cross-night coupling.
- [motion.py](lpcheck/motion.py) replayed Part 28 B's 40 transect-zero cases and matched the stored ladder LP and slope-aware energies and travel. On its 12 sampled UTC dates per site, median travel was **279.73° repo LP, 238.77° satlib, 236.67° slope-aware** per row per day. The satlib energy change was +0.0015 pp median [−0.0043, +0.0066]. `grid_motion.travel` counts successive samples on the same UTC date, which may bridge a night and exclude a continuous local afternoon at midnight UTC. Keeping only consecutive 10-minute samples gave **257.45°, 235.88°, 233.91°** respectively. This diagnostic excludes all gaps and does not reconstruct a physical stow cycle. The quoted LP travel penalty and planner-to-LP travel ratio should be restricted to the repo variant. Smoothness matters for the wear comparison.

### What the stored comparison files actually show

- `results/baseline_check.txt` and its CSV use the **chain core**. Grid LP lookup / sequence medians +1.91 / +1.89%, real +1.08 / +1.08%. Chain edges round to +0.50 and +0.30 pp against either, with 72 and 158 wins. This changes interpolation, the smoothing objective and the sample sequence together. In [example.py](lpcheck/example.py) I reordered the grid keys and joined to the full DP run one-to-one. The LP gains agree within 5×10⁻¹⁴ pp. Stored chain gains differ by up to 0.00042 pp synthetic and 0.00224 pp lidar. Sequence minus lookup has median −0.0012 pp [−0.0403, +0.1094] and −0.0027 [−0.0236, +0.0090]. **Full** DP versus sequence gives +0.824 and +0.627 pp, all wins. The cluster p-values in the baseline file concern the chain core. Do not attribute them to the new comparison.
- The weather-aware hybrid selects between lookup and a uniform half-cut schedule using the adjacent model before all-row scoring. Its +2.34% / +1.28% medians and the chain's +0.06 / +0.08 pp edges (98.6% / 78.1% wins) show why objective choice matters. The real hybrid bar failed. This is a new controller, not an alternative implementation of the beam LP.
- `results/baseline_ladder.txt` Part A uses 2.1 m collectors, 6 m pitch, resampled lidar and chain DP. Its +0.29% is median **100(DP/LP − 1)**, 160/160 wins. It is distinct from an edge in pp with slope-aware denominator. The ladder records 100 matching cases and 60 older cases at 15–16 times the weather energy scale. Part B reports only 21/40 sites matched the earlier motion study on every method. Keep results within matched runs. Neither ladder part is a journal-author validation.

### Scoring choices

In the headline runs `shading.py` projects panels onto the transverse line, unions every sun-side interval, treats tiny projected widths as zero and counts no ground, posts or torque tubes as occluders. It scores both methods with the same pvlib front beam (negative values clipped), isotropic sky and albedo 0.2 ground reflection. Beam alone is multiplied by the edge-band half-cut response (two independent halves of 12 cell rows), then diffuse is added and power summed with the nominal time interval. There is no clipping, temperature, inverter or dispatch model. The target is effective irradiance under that response. The LP maximizes a geometry proxy while DP uses weather and an electrical objective close to this score. A common evaluator is necessary but does not establish field superiority.

- In the 72 ten-row half-cut cases in `full_study.csv`, switching from adjacent pvlib to exact all-row scoring changed LP energy by median +0.0016% [−0.0073%, +0.2833%]. The chain edge went from +1.254 to +0.496 pp using each scorer's slope-aware baseline. The common all-row score substantially reduced the apparent advantage. The closed form differs in shadow geometry as well as reach.
- Stored sensitivities apply to the **repo** lookup. `position_check.txt` gives +0.53 instead of +0.50 pp for the synthetic chain edge when bands are assigned to their actual halves. In `perez_check.txt`, re-scoring the 24 Greensboro cases with Perez reduces the chain edge from +1.07 to +0.60 pp. On 40 real PVGIS cases it falls from +0.29 to +0.18. `cell_full.txt` gives +0.55 instead of +0.62 pp for full DP with single-diode half-cut scoring on 40 lidar sections. The score model can matter more than the lookup resolution. I did not repeat those studies, the replication, bifacial, 3D or measured-weather runs with satlib. The +1.15 pp measured-weather simulation in `realistic_full.txt` is still versus the repo lookup.

## Fig. 5 reproduction is qualitative

[Journal §III-A/B](https://www.researchgate.net/publication/399470678_A_Linear_Programming_Approach_to_Backtracking_for_Single-Axis_Trackers_on_Rolling_Terrain) uses 10,000 randomized sinusoidal profiles, 3 m pitch, **2 m width**, horizontal N–S axes, a clear day, independent strings, full-cut 1P and pvlib 0.11.0. It compares normalized DC energy to both average-slope and iterative rolling-terrain alternatives. The reported approximate gains are 5–10% and 1–2% respectively. The partial-shading percentages are 21.8%, 2.7%, 0.6% for slope-aware, rolling-terrain and LP. Their exact aggregation and numerical threshold are unclear.

`scripts/reproduce_lp.py` instead uses 200 profiles in the saved CSV, seed 2026, ten rows, three random sinusoids scaled to a continuous-slope target uniform from 0.5° to 20°, width 1.05 m, same pitch, Albuquerque on 2026-03-20 at 10-minute UTC samples, Ineichen clear sky at zero altitude. Its width comment fits the preprint only. The LP is the sequence variant. Slope-aware uses a least-squares plane, and flat backtracking and true tracking are extra controls. The iterative comparator is missing. The score is the repository proxy with adjacent pvlib shading, not a verified reconstruction of the authors' DC model or flat normalization. The original row count, sinusoid distributions, seed, site, date, time basis, solver settings, exact average-slope estimator and electrical parameters could not be recovered.

[example.py](lpcheck/example.py) replayed all 200 LP and slope-aware full-cut energies to relative tolerance 10⁻⁷, then changed only width.

| Width at 3 m pitch | LP gain vs slope-aware, min / median / max | Partial row-times, SA / LP | Times with any partial row, SA / LP |
|---|---:|---:|---:|
| 1.05 m, saved setup | 1.24 / 4.75 / 6.84% | 12.02 / 2.68% | 34.65 / 10.26% |
| 2.00 m, sensitivity | 1.78 / 13.09 / 20.14% | 23.20 / 2.85% | 58.74 / 10.67% |

The saved gain was positive in 200/200, p90 5.96%. The CSV uses `1e-6 < f < 1` averaged over **row-times**, although the script prints “timestamps.” Changing width alone changes GCR from 0.35 to 0.667. This is different from scaling all lengths together. Neither run reproduces the published shading rates or establishes a numerical Fig. 5 match. The independent annual comparison stands on its own.

## Suggested manuscript wording

**Abstract and results** (replace the unqualified method attribution and separate the two analyses)

> With perfect weather information and known row heights, the full program exceeded our LP implementation by a median 0.86 percentage points on 72 synthetic cases and 0.62 points on 160 lidar cross-sections. In a post hoc comparison using Anderson's public satlib implementation of the LP, the corresponding margins were 0.77 and 0.62 points. The full program scored higher in every case under the common half-cut, isotropic-sky simulation. Margins are paired differences in annual gain relative to field-plane slope-aware backtracking.

**Methods** (replace the LP description around lines 266–270)

> We implemented the interception-width LP of Anderson, Jensen and Riley for independently driven rows with ±60° limits. At each 0.5° projected-solar-zenith node we maximized total width over all rows, applying shade constraints between consecutive rows retained by the local-horizon test. We resolved ties by minimizing adjacent width differences and linearly interpolated the resulting angles. The half-cut and full-cut comparisons used zero shade allowance. This variant differs from the published temporal smoothing procedure. In a separate sensitivity analysis we evaluated satlib's backtrack_lp2d on the same grid and applied the same interpolation and energy model. That implementation maximizes retained-row width and smooths width curves over each backtracking period.

**Validation and limitations** (also qualify the introduction, discussion, “avoids shade entirely,” remaining-shade explanation and conclusion)

> Enumeration on 100 small random fields confirmed the primary LP optimum within 10⁻⁶ m of summed width. At zero allowance neither direct solver produced measurable panel overlap in the 358 tested positions where all rows passed the horizon test. Low-sun row exclusions and interpolation between grid nodes can leave shade. Agreement with pvlib to within 10⁻⁶ degrees applies to our sequence solver on one flat-field clear day. We did not reproduce the original study's terrain ensemble or DC simulation.

**Stronger baselines and motion**

> Solving at the observed solar positions with coupled width smoothing gave similar median chain-core margins to the lookup. In the 40-site motion replay, median daily travel per row was 280° with our lookup and 239° with satlib under the same sampling convention. Our original travel comparisons therefore depend on the LP implementation.

Use K. S. Anderson, A. R. Jensen and D. M. Riley in the bibliography. Cite the pinned software alongside the journal article. Label the original pre-registered outcomes and every other LP column as the repo variant unless independently rerun. Avoid “best published method,” “deployed form,” blanket shade avoidance, and transfer of the original confidence intervals or preregistration to satlib.

## Reproduction notes

All checks were local, with no weather downloads. Python 3.14.7, NumPy 2.5.4, SciPy 1.18.1, pandas 3.1.0, pvlib 0.16.1. The parent checkout supplied the environment, with this worktree's `src` first. For satlib I inspected the pinned LP file and [degree helpers](https://github.com/kandersolar/satlib/blob/cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6/src/satlib/_trigd.py), supplied both in memory with the helper import resolved inline, and called the unchanged solver functions. No downloaded package was installed or vendored. The scripts below also accept a local checkout of that revision on the Python path.

Run separately from the repository root with a compatible Python environment and existing caches. `SAT_SRC` denotes the pinned satlib checkout's `src` directory for the three author-code scripts. Use each of `grid` and `real` separately for the mode argument. Each study check here ran under five minutes. The full DP and historical studies were read from results.

```sh
export PYTHONPATH="src:scripts:${SAT_SRC}"
python -B -m pytest -p no:cacheprovider -q tests/test_core.py -k lp_
python -B docs/journal/lpcheck/vertices.py
python -B docs/journal/lpcheck/example.py
python -B docs/journal/lpcheck/smooth.py grid
python -B docs/journal/lpcheck/author.py grid
python -B docs/journal/lpcheck/confirm.py grid
python -B docs/journal/lpcheck/motion.py
```
