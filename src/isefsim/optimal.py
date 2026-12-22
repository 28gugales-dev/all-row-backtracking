"""Exact per-step optimum of per-row rotations by dynamic programming over the row chain ("RowChain DP").

Shade only passes from a row to its sun-side neighbour (the evaluator's assumption in `shading`, and the LP's), so one
step's energy is Σ_i unary(θ_i) + pair(θ_i, θ_sunside): a chain. Viterbi over a rotation grid finds the grid-exact
optimum of the *evaluator's own* energy, for any electrical rung and any weather, in O(N·K²). No beam-only proxy, no shade
cap: it may accept shade or sacrifice a row when that yields more energy.
"""
import numpy as np
import pvlib

from .baselines import slope_aware
from .shading import beam_multiplier, pair_sky_loss, poa_parts
from .solar import AXIS_AZIMUTH

GRID = np.arange(-60.0, 60.0 + 1e-9, 1.0)


def _unary(sun, grid, albedo):
    """beam[t, k] (unshaded) and rest[t, k] (sky + ground diffuse) for every rotation on the grid."""
    beam, rest = poa_parts(np.asarray(grid, float)[None, :], sun, albedo)
    return np.broadcast_to(beam, (len(sun), len(grid))), np.broadcast_to(rest, (len(sun), len(grid)))


def _pair_f(field, zen, az, ps, grid):
    """f[j, a, b]: shaded fraction of the shaded row of pair j at rotation grid[a] when its shading row is at grid[b].
    Pair j is rows (j, j+1); the shaded row is j when the sun is west (ps > 0), j+1 when it's east, as in `shading`."""
    if ps == 0:
        return np.zeros((field.n - 1, len(grid), len(grid)))
    f = pvlib.shading.shaded_fraction1d(zen, az, AXIS_AZIMUTH, grid[None, :, None], collector_width=field.width,
                                        pitch=np.diff(field.u)[:, None, None],
                                        cross_axis_slope=field.pair_slope()[:, None, None],
                                        shading_row_rotation=grid[None, None, :])
    return np.nan_to_num(f)


def _chain(beam, rest, f, mult, ref, eps, ban=None, add=None):
    """Viterbi down-sun along the chain. f[j] couples chain position j+1 (shaded, axis 1) to position j (shading, axis 2).
    ban[pos, k]: angles a row may not take this step (hard turn-rate limit). add[j]: extra pairwise power, same axes."""
    K = len(beam)
    pen = eps * np.abs(ref)                      # tiny tie-break toward the reference angles, never worth real energy
    if ban is not None:
        pen = pen + 1e12 * ban
    M = beam + rest - pen[0]                     # chain position 0 is the sun-most row: never shaded
    back = []
    for j in range(len(f)):
        cand = (beam * mult(f[j]).T).T + rest[:, None] - pen[j + 1][:, None] + M[None, :]   # [a (this row), b (sun-side)]
        if add is not None:
            cand = cand + add[j]
        b = cand.argmax(axis=1)
        back.append(b)
        M = cand[np.arange(K), b]
    k = [int(M.argmax())]
    for b in reversed(back):
        k.append(int(b[k[-1]]))
    return k[::-1]


def _pair_mult(field, zen, az, ps, grid, mult, height_sigma, draws):
    """Kept-beam multiplier per pair, [pair, a, b]. With height_sigma > 0 it is the expectation over independent
    row-height errors. A pair's shading depends only on its own height difference, which is N(0, 2σ²) whatever the
    other rows do, so the expected step energy is still a chain (Viterbi stays exact for it) and each pair's
    expectation is a 1-D Gauss-Hermite sum with `draws` nodes. Shifting every row by node·k shifts every pair's
    difference by the same node at once."""
    if height_sigma <= 0:
        return mult(_pair_f(field, zen, az, ps, grid))
    x, w = np.polynomial.hermite_e.hermegauss(draws)
    acc = 0.0
    for xi, wi in zip(x, w / w.sum()):
        shifted = type(field)(field.u, field.z + xi * height_sigma * np.sqrt(2) * np.arange(field.n), field.width)
        acc = acc + wi * mult(_pair_f(shifted, zen, az, ps, grid))
    return acc


def rowchain_dp(field, sun, electrical="linear", albedo=0.2, grid=GRID, ref=None, eps=1e-6, travel=0.0, max_step=None,
                height_sigma=0.0, draws=5, sky_mask=False):
    """Rotations theta[t, i] maximizing the step energy of `shading.energy` (on the grid) at every time step.
    `ref[t, i]`: tie-break target (default true tracking, clipped to the grid).
    `travel` > 0 (W/m² per degree): charge each row for motion beyond what slope-aware backtracking makes over the same
    step (same day). The charge is per row, so the step stays a chain and stays exact; across time it is greedy (no look-ahead).
    `max_step` (degrees per time step): hard turn-rate limit, each row stays within that of its previous angle (same day);
    exact per step under the limit, greedy across time.
    `height_sigma` (m): row heights are uncertain by this much (survey error); maximize the expected energy instead.
    `sky_mask`: plan with the isotropic sky that neighbours block, a time-independent pairwise loss scaled by DHI
    (PREREG Part 15; neighbours only, like shade)."""
    beam, rest = _unary(sun, grid, albedo)
    zen, az, ps = (sun[c].to_numpy() for c in ("apparent_zenith", "azimuth", "psza"))
    mult = lambda f: beam_multiplier(f, electrical)
    if ref is None:
        ref = np.repeat(np.clip(ps, grid[0], grid[-1])[:, None], field.n, axis=1)
    T, n = len(ps), field.n
    out = np.zeros((T, n))
    day = sun.index.date
    sa = slope_aware(field, sun)[:, 0] if travel > 0 else None
    L = pair_sky_loss(field, grid) if sky_mask else None                          # [pair, a (row j), b (row j+1)]
    dhi = sun.dhi.to_numpy()
    for t in range(T):
        f = _pair_mult(field, zen[t], az[t], ps[t], grid, mult, height_sigma, draws)   # kept-beam multiplier
        moving = travel > 0 and t > 0 and day[t] == day[t - 1]
        # moving: free to move as much as slope-aware backtracking does this step, charged only for extra motion
        target = np.clip(out[t - 1] + sa[t] - sa[t - 1], grid[0], grid[-1]) if moving else ref[t]
        dist = np.abs(grid[None, :] - target[:, None])          # [row, k]
        if ps[t] > 0:   # sun west: chain runs from the west end (row n-1) eastward; pair j=(n-2-c, n-1-c)
            order = np.arange(n)[::-1]
            fc = f[::-1]
        else:           # sun east: chain runs from row 0 westward; pair j=(c, c+1), shaded = c+1
            order = np.arange(n)
            fc = f
        ban = None
        if max_step is not None and t > 0 and day[t] == day[t - 1]:
            # the grid point nearest the previous angle is always allowed, so the limit never empties a row's choices
            near = np.abs(grid[None, :] - out[t - 1][:, None])
            ban = (near > max_step + 1e-9) & (near > near.min(axis=1, keepdims=True))
            ban = ban[order]
        # pair j's loss in chain axes [shaded row, sun-side row]: (row j, row j+1) when the sun is west, transposed if east
        add = None if L is None else -dhi[t] * (L[::-1] if ps[t] > 0 else L.transpose(0, 2, 1))
        k = _chain(beam[t], rest[t], fc, lambda g: g, dist[order], travel if moving else eps * max(1.0, beam[t].max()), ban,
                   add)
        out[t, order] = grid[k]
    return out


def rowchain_plan(field, sun, electrical="linear", albedo=0.2, grid=GRID, max_step=None, travel=0.0, sweeps=8,
                  init=None, eps=1e-6):
    """Plan-ahead version: maximize the day's total Σ_t Σ_i P_i − travel·Σ|Δθ| (travel in W/m² per degree) subject to
    |Δθ| ≤ max_step per step, each day planned as a whole (same neighbour-only model as `rowchain_dp`).
    Block coordinate ascent: each row in turn takes its exact best whole-day path (Viterbi over time, O(T·K²)) given its
    two neighbours' paths, which covers every term that row affects; sweeps repeat until no row changes. The objective
    never decreases, so the result is never worse than `init` (default: the greedy per-step DP under the same limit).
    A local optimum over (rows × time), not a proven global one."""
    beam, rest = _unary(sun, grid, albedo)
    zen, az, ps = (sun[c].to_numpy() for c in ("apparent_zenith", "azimuth", "psza"))
    mult = lambda f: beam_multiplier(f, electrical)
    n, K = field.n, len(grid)
    if init is None:
        init = rowchain_dp(field, sun, electrical, albedo, grid, max_step=max_step)
    k_all = np.abs(grid[None, None, :] - np.asarray(init)[:, :, None]).argmin(axis=2)          # [t, row] grid index
    step = np.abs(grid[:, None] - grid[None, :])                                                 # [from, to]
    trans = -travel * step - (1e12 * (step > max_step + 1e-9) if max_step is not None else 0.0)
    out = np.zeros((len(ps), n))
    day = sun.index.date
    for d in dict.fromkeys(day):
        ts = np.flatnonzero(day == d)
        F = np.stack([_pair_f(field, zen[t], az[t], ps[t], grid) for t in ts]).astype(np.float32)  # [t, pair, a, b]
        B, Rr, sgn = beam[ts], rest[ts], np.sign(ps[ts])
        pen = eps * np.maximum(1.0, B.max(axis=1, keepdims=True)) * np.abs(grid[None, :] - np.clip(ps[ts], grid[0], grid[-1])[:, None])
        k = k_all[ts].copy()
        T = len(ts)
        tt = np.arange(T)
        for _ in range(sweeps):
            changed = False
            for i in range(n):
                U = Rr - pen + B * mult(np.zeros((T, K)))
                for t_sign, own_pair, s, dn, dn_pair in ((1, i, i + 1, i - 1, i - 1), (-1, i - 1, i - 1, i + 1, i)):
                    m = sgn == t_sign
                    if not m.any():
                        continue
                    if 0 <= s < n:      # shaded by its sun-side neighbour s: f[pair, a = θ_i, b = θ_s]
                        f_own = F[m, own_pair][np.arange(m.sum()), :, k[m, s]]
                        U[m] = Rr[m] - pen[m] + B[m] * mult(f_own)
                    if 0 <= dn < n:     # shades its down-sun neighbour dn: f[pair, a = θ_dn, b = θ_i]
                        f_dn = F[m, dn_pair][np.arange(m.sum()), k[m, dn], :]
                        kd = k[m, dn]
                        U[m] += B[m][np.arange(m.sum()), kd][:, None] * mult(f_dn)
                V, back = U[0].copy(), np.zeros((T, K), int)
                for t in range(1, T):
                    cand = V[:, None] + trans                                   # [from, to]
                    back[t] = cand.argmax(axis=0)
                    V = cand[back[t], np.arange(K)] + U[t]
                path = np.zeros(T, int)
                path[-1] = int(V.argmax())
                for t in range(T - 1, 0, -1):
                    path[t - 1] = back[t][path[t]]
                if (path != k[:, i]).any():
                    changed = True
                    k[:, i] = path
            if not changed:
                break
        out[ts] = grid[k]
    return out


def _overlap(lo1, hi1, lo2, hi2):
    return np.clip(np.minimum(hi1, hi2) - np.maximum(lo1, lo2), 0.0, None)


def _union_f(L, H):
    """f[m, p]: share of chain position p's projected interval [L, H] covered by positions < p (every sun-side row),
    for each candidate m. Union length by a sweep over the intervals sorted by their low end."""
    M, n = L.shape
    f = np.zeros((M, n))
    for p in range(1, n):
        a, b = L[:, p:p + 1], H[:, p:p + 1]
        lo, hi = np.clip(L[:, :p], a, b), np.clip(H[:, :p], a, b)
        i = np.argsort(lo, axis=1)
        lo, hi = np.take_along_axis(lo, i, 1), np.take_along_axis(hi, i, 1)
        done = np.concatenate([lo[:, :1], np.maximum.accumulate(hi, axis=1)[:, :-1]], axis=1)   # covered so far
        f[:, p] = np.clip(hi - np.maximum(lo, done), 0, None).sum(1) / np.maximum(b - a, 1e-12)[:, 0]
    return np.clip(f, 0, 1)


def _polish(ks, lo, hi, beam, rest, pen, mult, sweeps=20):
    """Best of the chain solutions `ks` under all-row shading, then coordinate ascent: one row at a time takes its best
    angle given the others, until no single-row change adds power. Never lowers the all-row step energy."""
    n, K = lo.shape
    pos = np.arange(n)
    energy = lambda X: (beam[X] * mult(_union_f(lo[pos, X], hi[pos, X])) + rest[X] - pen[X]).sum(1)
    e = energy(np.array(ks))
    x, cur = np.array(ks[int(e.argmax())]), e.max()
    for _ in range(sweeps):
        moved = False
        for p in range(n):
            X = np.repeat(x[None], K, 0)
            X[:, p] = np.arange(K)
            e = energy(X)
            k = int(e.argmax())
            if e[k] > cur + 1e-9 * max(1.0, abs(cur)):
                x[p], cur, moved = k, e[k], True
        if not moved:
            break
    return x


def rowchain_dp_exact(field, sun, electrical="linear", albedo=0.2, grid=GRID, reach=2, eps=1e-6, refine=False):
    """Per-step optimum under `shading.shaded_fraction_exact` geometry with shade from the `reach` (1 or 2) nearest
    sun-side rows. reach=2 carries the state (θ_p, θ_{p−1}) along the chain: O(N·K³), exact whenever no row three away
    can reach (checked: `reach3_steps` in the returned info). Steps where no row two away can reach run the K² chain on
    the same geometry, which is then exact too.
    refine=True (PREREG Part 16): on steps where a row farther than the modelled reach could still shade, take the
    better of the reach-1 and reach-2 chains under all-row shading and polish it row by row (`_polish`), so the result
    is exact where farther rows can't reach and never below either chain where they can. Returns (theta[t, i], info)."""
    beam, rest = _unary(sun, grid, albedo)
    zen, ps = sun.apparent_zenith.to_numpy(), np.radians(sun.psza.to_numpy())
    mult = lambda f: beam_multiplier(f, electrical)
    T, n, w = len(ps), field.n, field.width
    gap = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])               # chain distance between rows
    out = np.zeros((T, n))
    info = {"reach2_steps": 0, "reach3_steps": 0, "refined_steps": 0}
    for t in range(T):
        ref = np.clip(np.degrees(ps[t]), grid[0], grid[-1])
        if zen[t] >= 90:
            out[t] = grid[np.abs(grid - ref).argmin()]
            continue
        pen = eps * max(1.0, beam[t].max()) * np.abs(grid - ref)
        if ps[t] == 0 or beam[t].max() <= 0:          # no row-to-row shade: each row takes its own best (diffuse stow)
            out[t] = grid[int(np.argmax(beam[t] + rest[t] - pen))]
            continue
        order = np.arange(n)[::-1] if ps[t] > 0 else np.arange(n)       # chain position 0 = sun-most row
        c = (field.u * np.cos(ps[t]) - field.z * np.sin(ps[t]))[order]
        h = w / 2 * np.abs(np.cos(np.radians(grid) - ps[t]))             # [K] projected half-width by angle
        lo, hi = c[:, None] - h[None, :], c[:, None] + h[None, :]          # [pos, K]
        size = np.maximum(2 * h, 1e-12)
        near = np.abs(c[:, None] - c[None, :]) < w                         # position-only test: may reach
        two = reach >= 2 and (near & (gap == 2)).any()                     # can any row two away reach?
        info["reach3_steps"] += int((near & (gap >= 3)).any())
        V1 = beam[t] + rest[t] - pen                                        # position 0, never shaded
        back = []
        for p in range(1, n):
            f = _overlap(lo[p][:, None], hi[p][:, None], lo[p - 1][None, :], hi[p - 1][None, :]) / size[:, None]
            cand = beam[t][:, None] * mult(f) + rest[t][:, None] - pen[:, None] + V1[None, :]
            b = cand.argmax(axis=1)
            back.append(b)
            V1 = cand[np.arange(len(grid)), b]
        k = [int(V1.argmax())]
        for b in reversed(back):
            k.append(int(b[k[-1]]))
        ks = [k[::-1]]
        if two:
            info["reach2_steps"] += 1
            V1 = beam[t] + rest[t] - pen
            f1 = _overlap(lo[1][:, None], hi[1][:, None], lo[0][None, :], hi[0][None, :]) / size[:, None]
            V = beam[t][:, None] * mult(f1) + rest[t][:, None] - pen[:, None] + V1[None, :]   # V[a=θ_1, b=θ_0]
            back = []
            A, B, C = (slice(None), None, None), (None, slice(None), None), (None, None, slice(None))
            for p in range(2, n):
                if not near[p, p - 2]:           # row p−2 can't reach row p at any angle: the K² step, same result
                    best = V.argmax(axis=1)                                     # best θ_{p-2} for each θ_{p-1}
                    f1 = _overlap(lo[p][:, None], hi[p][:, None], lo[p - 1][None, :], hi[p - 1][None, :]) / size[:, None]
                    back.append(np.broadcast_to(best, (len(grid), len(grid))))
                    V = beam[t][:, None] * mult(f1) + rest[t][:, None] - pen[:, None] + V[np.arange(len(grid)), best][None, :]
                    continue
                o1 = _overlap(lo[p][A], hi[p][A], lo[p - 1][B], hi[p - 1][B])
                o2 = _overlap(lo[p][A], hi[p][A], lo[p - 2][C], hi[p - 2][C])
                o12 = np.clip(np.minimum(np.minimum(hi[p][A], hi[p - 1][B]), hi[p - 2][C])
                              - np.maximum(np.maximum(lo[p][A], lo[p - 1][B]), lo[p - 2][C]), 0.0, None)
                f = np.clip((o1 + o2 - o12) / size[A], 0, 1)                 # [a, b, c]: union of the two shadows
                cand = beam[t][A] * mult(f) + rest[t][A] - pen[A] + V[None, :, :]
                cc = cand.argmax(axis=2)                                        # best θ_{p-2} for each (θ_p, θ_{p-1})
                back.append(cc)
                V = np.take_along_axis(cand, cc[:, :, None], axis=2)[:, :, 0]
            a, b = np.unravel_index(int(V.argmax()), V.shape)
            k = [a, b]                                                          # positions n-1, n-2
            for cc in reversed(back):
                k.append(int(cc[k[-2], k[-1]]))
            ks = [k[::-1]] + (ks if refine else [])
        if refine and (near & (gap > (2 if two else 1))).any():
            info["refined_steps"] += 1
            ks = [_polish(ks, lo, hi, beam[t], rest[t], pen, mult)]
        out[t, order] = grid[np.array(ks[0])]
    return out, info


def uniform_optimum(field, sun, electrical="linear", albedo=0.2, grid=GRID):
    """Best single rotation for the whole field at each step (same evaluator): captures diffuse stow and the best
    field-wide shade trade-off, but nothing row-specific. The fair baseline for what per-row control adds."""
    beam, rest = _unary(sun, grid, albedo)
    zen, az, ps = (sun[c].to_numpy() for c in ("apparent_zenith", "azimuth", "psza"))
    out = np.zeros((len(ps), field.n))
    idx = np.arange(len(grid))
    for t in range(len(ps)):
        f = _pair_f(field, zen[t], az[t], ps[t], grid)[:, idx, idx]          # [pair, k] both rows at grid[k]
        e = field.n * (beam[t] + rest[t]) - (beam[t][None, :] * (1 - beam_multiplier(f, electrical))).sum(0)
        out[t] = grid[int(e.argmax())]
    return out
