# When does the neighbour suffice?

## Geometry and proposition

Fix one daylight instant and one schedule. Assume finitely many opaque, zero-thickness, infinitely long parallel rows with horizontal north–south axes through the collector centres. Use parallel rays, no ground or hardware occlusion and strictly separated horizontal footprints in row order (pitch greater than width suffices). In the cross-section let u increase westward and z upward. The unit direction towards the projected sun is (sin ψ, cos ψ), with ψ positive in the west. A point on row i is

    (uᵢ, zᵢ) + s (cos θᵢ, −sin θᵢ),     −w/2 ≤ s ≤ w/2.

Its scalar projection on (cos ψ, −sin ψ) is cᵢ + s cos(θᵢ − ψ), where cᵢ = uᵢ cos ψ − zᵢ sin ψ. Thus its image is the closed interval Iᵢ = [cᵢ − hᵢ, cᵢ + hᵢ], with hᵢ = (w/2)|cos(θᵢ − ψ)|. The centre is independent of rotation.

**Proposition.** Number rows in order of increasing u. For ψ > 0 the sunward rows of i have indices j > i and the neighbour is i + 1. For ψ < 0 they have j < i and the neighbour is i − 1. Let J be the neighbour's projected interval, empty if absent. Write λ for ordinary length. For a target with λ(Iᵢ) > 0 the fraction shaded by all sunward rows equals the fraction shaded by the neighbour alone **if and only if**, for each farther sunward j,

    λ((Iᵢ ∩ Iⱼ) ∖ J) = 0.

Apply this separately to every target for equality of fraction vectors. At ψ = 0 no ray can cross horizontally to another footprint. A target projected to a point has zero incident direct power in this model. Assign its shaded fraction zero by convention, without dividing by zero. A point caster covers zero length on every positive-width target.

**Proof.** Two points have the same scalar projection precisely when their difference is parallel to the projected ray. For ψ > 0 a point on a higher-index row has strictly larger u than every target point, so at the same projection it is a positive distance towards the sun. A lower-index point is behind. For ψ < 0 the sign of the u component of the ray reverses, making exactly the lower indices sunward. This uses footprint order even if projected centres exchange order. For ψ = 0 rays keep u fixed, which proves the separate assertion. For a nondegenerate target its projection has constant nonzero absolute derivative in s. Thus the covered physical fraction is the covered projected length divided by λ(Iᵢ), including when orientation reverses.

The neighbour covers A = Iᵢ ∩ J. All coverage is the disjoint union of A and the union over farther j of Dⱼ = (Iᵢ ∩ Iⱼ) ∖ J. These sets are measurable. The excess fraction is λ(∪Dⱼ)/λ(Iᵢ). Each Dⱼ lies in that union, so zero excess forces each length to vanish. Conversely, finite subadditivity bounds the numerator by the sum of their lengths, zero under the condition. The empty union gives zero at the sunward boundary. This proves both implications.

Open or closed endpoints make no difference. In target, neighbour, farther order, [0,1], [2,3], [1,2] gives a missed point at 1 yet both fractions vanish. Literal containment would reject this case. A farther band contained in the neighbour adds nothing, even if the neighbour lies strictly inside the target. Positive extra length can leave power unchanged under a saturated loss curve or zero DNI, so equal power cannot establish the converse for geometry.

On a plane with equal rotations the centres progress monotonically with u (possibly with zero increment), and the intervals have equal length. Any point in target and farther intervals then belongs to the interval at every intermediate centre. This sufficient condition at a schedule need not persist as angles vary. A certificate for optimization requires equality for **all** relevant candidates, or another valid bound on the optimum. A conservative angle-independent exclusion is |cᵢ − cⱼ| ≥ w, since hᵢ + hⱼ ≤ w. Equality permits contact only. For flat pitch d and separation m this means md cos ψ ≥ w in daylight, symmetric in ψ. Check every omitted pair on irregular terrain. The absence of overlap at distance two alone says nothing about distance three.

## Exact finite-grid problem

Reindex from the sunward end, p = 0,…,N−1, reversing physical row order for positive ψ. Let a index a rotation on a common sorted K-point grid. With a specified reach r use the projected union fraction Fₚ of the previous min(p,r) rows on the target. Set F₀ = 0. The stage reward is

    qₚ(a, …) = Bₚ(a) M(Fₚ) + Dₚ(a) − Pₚ(a).

B is front beam, D is unmasked sky plus reflected irradiance, P is any fixed unary cost. The journal runs set P = 0. For the edge-band half-cut proxy M(f) = [clip(1−24f) + clip(1−24(f−1/2))]/2 with clipping to [0,1]. This assumes independent halves and treats total shaded length as a band from an edge. Exact interval geometry does not imply an exact electrical response.

For reach one, store the best prefix value ending in angle a and an attaining predecessor at each update.

    V₀(a) = q₀(a)
    Vₚ(a) = max_b [ Vₚ₋₁(b) + qₚ(a,b) ]                 p ≥ 1

For reach two, let a be current, b previous and c two back. The numerator of Fₚ is the sum of the two target–caster intersection lengths minus the triple intersection length, by inclusion–exclusion.

    V₁(a,b) = q₀(b) + q₁(a,b)
    Vₚ(a,b) = max_c [ Vₚ₋₁(b,c) + qₚ(a,b,c) ]          p ≥ 2

For N = 1 take max q₀. Otherwise maximize the last table over all its indices. Follow the stored maximizing indices backwards, shifting (a,b) to (b,c) at reach two, then undo the reindexing. Every row's beam, including the first and last, occurs once. If p−2 cannot reach p, maximize the previous table over c once per b and broadcast the predecessor over a.

**Proof of optimality for the stated objective.** The initial table enumerates all possible prefixes of its length. For a fixed final state, partition longer prefixes by the discarded predecessor. Within each part, appending a adds exactly the displayed reward independent of earlier choices. By induction the stored shorter maximum bounds every such prefix and its attaining path realizes the bound after extension. Taking the maximum over the partition therefore gives exactly the desired value and a realizing path. Maximizing the terminal state covers all schedules. The same argument carries the last r indices for larger fixed reach. With constant-time rewards, reach one and two respectively cost O(NK²) and O(NK³) time and O(NK) and O(NK²) traceback storage. The vectorized implementation also uses temporary pair or cubic arrays and an O(N²) separation matrix. Independent instants with positive weights can be optimized separately only in the absence of temporal coupling.

## Scope of the code in src/isefsim/optimal.py

* `rowchain_dp` uses pvlib adjacent fractions. The recurrence applies to its supplied pair tables. The proposition compares interval unions only. For u = (0,1), z = (0,0.2), w = 0.5, rotations (25°,5°) and due-west zenith 80°, the adjacent formula gives about 0.807 versus 0.451 for intervals even though no row is skipped.
* `rowchain_dp_exact` implements the interval recurrences for reach 1 or 2. It always computes reach one on active steps, adds reach two where a second caster may reach, and uses the cheaper update elsewhere. A larger argument does not implement arbitrary reach. Daylight with ψ = 0 or no positive beam takes a common unary maximizer. Night returns a reference grid point and is excluded here. Reach counts are conservative flags on processed steps, not observations of actual shading.
* With reach two and `refine=True`, where no more distant caster can contribute, the grid optimum also solves the all-row model, subject to numerical conventions below. Otherwise `_polish` starts from the better available chain under its all-row objective. It tries every angle one row at a time, accepting only increases above 1e−9 max(1, |current value|). Accepted moves monotonically improve that same objective. A whole unchanged sweep certifies only coordinate optimality to that tolerance. Twenty sweeps can end after a change. The solver reports refined steps but no convergence flag. There is no general local or global certificate, continuous-angle guarantee or comparison guarantee against another grid, hybrid, LP, pvlib chain or different scorer.
* `rowchain_plan` uses a separate adjacent objective per calendar date, float32 pair fractions, a unary reference penalty and absolute travel charge. With feasible initialization and a binding numerical barrier (1e12 for forbidden transitions), fixing the other paths leaves the row's own reward, the affected down-sun reward and its transitions. Temporal Viterbi maximizes that block by the same prefix argument. A completed unchanged sweep supports block optimality only for this internal objective. Eight sweeps, path changes on ties, rounding and date gaps preclude a general certificate. Greedy `rowchain_dp` with motion instead optimizes one instant conditional on the past. Neither is used in the experiment.

## Numerical findings and proposed minimal fixes (unapplied)

1. The default “tie-break” changes strict energy rankings. Both per-step programs normally subtract eps × max(1, maximum grid beam) × absolute distance in degrees to the reference, typically clipped true tracking. On the two-row flat fixture in `test_eps_is_not_lexicographic`, ψ = zenith = 40°, azimuth 270°, DNI 800, DHI 803.680746 and GHI 1416.5163, the default 1e−6 selects 31° at 1556.667958 W/m² per row. Zero selects 30° at 1556.668267. This contradicts the unqualified energy-optimum description. The smallest fix for the experiment is the explicit `eps=0` already in the driver. For a raw-energy API change the relevant default to zero, keeping the penalty opt-in. No recurrence change is needed.
2. At grazing incidence `shaded_fraction_exact` skips target lengths below 1e−12 m. The internal routines divide by a floored length instead. For w = 1, u = (0,2), z = u cot 60°, ψ = 60° and θ = (−30°,60°), the public fraction is 0 and `_union_f` gives 0.00006123234. Floating-point cos(−90°) leaves a tiny positive length. The measured beam is 1.78e−13 W/m² and power discrepancy below 1e−10 W/m². See `test_numeric_grazing_convention`. Minimal patch for this numerical bug in `optimal.py`, using infinity to suppress contributions for degenerate targets, in `_union_f` and `rowchain_dp_exact` respectively

       / np.where(b - a < 1e-12, np.inf, b - a)[:, 0]
       size = np.where(2 * h < 1e-12, np.inf, 2 * h)

   For bitwise consistency near the cutoff use the same endpoint subtraction per target in both routines. These guards cannot remove general floating-point differences.

## Finite checks

`tests/test_journal_core.py` enumerates 13³ schedules at seven steps and 7⁵ at four mixed steps, rescoring each via the public interval scorer. Relative regret uses max(1, |best|) as denominator. At eps zero both truncated problems had maximum regret zero against their respective oracles (required ≤ 1e−9). Full had zero on three rows. On five rows maximum **all-row** regret was 0.000479323, despite no residual single-row improvement above tolerance. All three polish calls took two sweeps, none reached 20. This is a counterexample to global exactness of refinement.

For three rows and four times the tests replace each row by every feasible grid path, retaining the other paths, using the planner's float32 adjacent fractions. With an eight-sweep budget the fixture stopped after three, with zero residual. Forcing one sweep left a 30.3160 improvement in summed penalized reward on the middle row. This illustrates a stopping limit, not a failed recurrence. Sweep counts, limit reaches and residuals in these fixtures are recorded as pytest properties. No annual convergence audit is implied.
