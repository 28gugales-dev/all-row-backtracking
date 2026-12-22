"""Reproduction of Anderson, Jensen & Riley's LP backtracking (IEEE JPV 2026; TechRxiv 175695867).

Variable: interception width W_i = ℓ·cos(θ_i − θ_s) per row (θ_s = projected solar zenith angle). Per time step:
maximize Σ W_i subject to, for each feasible row and the next feasible row behind it (eq. 10–11),
    ½·W_shading + (½ − f*)·W_shaded ≤ W_max,   W_max = Δu·cos(θ_s − β_c)/cos β_c,
plus the mechanical-limit bounds of eq. 12–13. Step 1 (infeasible rows) is implemented as in the paper.
The LP is degenerate: e.g. on flat ground "every other row edge-on, neighbours wider" ties uniform backtracking.
`lp_backtracking` does the paper's step 3 over the whole day: keep every step at its maximal ΣW, minimize Σ|Δ²_t W|
(time smoothness), then among those minimize Σ|W_i − W_{i+1}| (spatial evenness; L1 smoothing alone still ties).
`solve_step` is the one-step real-time variant (spatial evenness only).
"""
import numpy as np
from scipy import sparse
from scipy.optimize import linprog


def _feasible_rows(u, z, ps):
    """Step 1: iteratively drop the rear member of the worst pair until |θ_s − β_c| ≤ 90° for all adjacent feasible pairs."""
    keep = list(range(len(u)))
    while len(keep) > 1:
        k = np.array(keep)
        beta = np.degrees(np.arctan2(z[k[:-1]] - z[k[1:]], np.diff(u[k])))
        excess = np.abs(ps - beta) - 90
        j = int(np.argmax(excess))
        if excess[j] <= 0:
            break
        # rear (shaded) member: the west row of the pair when the sun is east (ps < 0), else the east row
        keep.remove(keep[j + 1] if ps < 0 else keep[j])
    return keep


def _bounds(ps, width, max_angle):
    lo = min(max(0.0, width * np.cos(np.radians(ps + max_angle))), max(0.0, width * np.cos(np.radians(ps - max_angle))))
    hi = width if abs(ps) <= max_angle else width * np.cos(np.radians(abs(ps) - max_angle))
    return lo, hi


def _first_stage(field, ps, f_cap, max_angle):
    """Shade-cap constraints A·W ≤ b, the common bounds (lo, hi), and the maximal Σ W for one time step."""
    u, z, ell, n = field.u, field.z, field.width, field.n
    keep = _feasible_rows(u, z, ps)
    A, b = [], []
    for a, c in zip(keep[:-1], keep[1:]):        # a east of c
        beta = np.arctan2(z[a] - z[c], u[c] - u[a])
        wmax = (u[c] - u[a]) * np.cos(np.radians(ps) - beta) / np.cos(beta)
        shading, shaded = (c, a) if ps > 0 else (a, c)
        row = np.zeros(n)
        row[shading] += 0.5
        row[shaded] += 0.5 - f_cap
        A.append(row)
        b.append(wmax)
    lo, hi = _bounds(ps, ell, max_angle)
    A = np.array(A).reshape(-1, n)
    res = linprog(-np.ones(n), A_ub=A if len(b) else None, b_ub=np.array(b) if len(b) else None,
                  bounds=[(lo, hi)] * n, method="highs")
    if not res.success:
        raise RuntimeError(f"LP failed at psza={ps:.2f}: {res.message}")
    return A, np.array(b), (lo, hi), -res.fun


def _floor(best):
    return best - 1e-9 * max(1.0, best)


def _to_theta(w, ps, ell):
    return ps - np.sign(ps) * np.degrees(np.arccos(np.clip(w, 0, ell) / ell))


def solve_step(field, ps, f_cap=0.0, max_angle=60):
    """Rotations (deg) for one time step with projected solar zenith ps (deg)."""
    n, ell = field.n, field.width
    A, b, (lo, hi), best = _first_stage(field, ps, f_cap, max_angle)
    x = None
    if n > 1:
        # second stage over [W (n), t (n-1)]: min Σt, t_i ≥ |W_i − W_{i+1}|, same constraints, ΣW ≥ best (to rounding)
        D = np.eye(n - 1, n) - np.eye(n - 1, n, 1)
        I = np.eye(n - 1)
        A2 = np.vstack([np.hstack([A, np.zeros((len(b), n - 1))]),
                        np.hstack([D, -I]), np.hstack([-D, -I]),
                        np.hstack([-np.ones((1, n)), np.zeros((1, n - 1))])])
        b2 = np.concatenate([b, np.zeros(2 * (n - 1)), [-_floor(best)]])
        res2 = linprog(np.r_[np.zeros(n), np.ones(n - 1)], A_ub=A2, b_ub=b2,
                       bounds=[(lo, hi)] * n + [(0, None)] * (n - 1), method="highs")
        if res2.success:
            x = res2.x[:n]
    if x is None:
        x = linprog(-np.ones(n), A_ub=A if len(b) else None, b_ub=b if len(b) else None,
                    bounds=[(lo, hi)] * n, method="highs").x
    return _to_theta(x, ps, ell)


def lp_backtracking(field, sun, f_cap=0.0, max_angle=60):
    """Rotations theta[t, i] for every time step in `sun` (needs a 'psza' column; rows of `sun` contiguous in time)."""
    ps = sun.psza.to_numpy()
    T, n = len(ps), field.n
    if T < 3 or n < 2:
        return np.array([solve_step(field, p, f_cap, max_angle) for p in ps])
    steps = [_first_stage(field, p, f_cap, max_angle) for p in ps]
    nW, nS, nD = T * n, (T - 2) * n, T * (n - 1)
    I_t, I_n = sparse.eye(T), sparse.eye(n)
    D2 = sparse.kron(sparse.diags([1.0, -2.0, 1.0], [0, 1, 2], shape=(T - 2, T)), I_n)   # second differences in time
    D1 = sparse.kron(I_t, sparse.diags([1.0, -1.0], [0, 1], shape=(n - 1, n)))          # neighbour differences
    Z = lambda r, c: sparse.csr_matrix((r, c))
    cap = sparse.block_diag([sparse.csr_matrix(a.reshape(-1, n)) for a, *_ in steps], format="csr")
    rows = [sparse.hstack([cap, Z(cap.shape[0], nS + nD)]),
            sparse.hstack([sparse.kron(I_t, -np.ones((1, n))), Z(T, nS + nD)]),         # Σ_i W_ti ≥ best_t
            sparse.hstack([D2, -sparse.eye(nS), Z(nS, nD)]), sparse.hstack([-D2, -sparse.eye(nS), Z(nS, nD)]),
            sparse.hstack([D1, Z(nD, nS), -sparse.eye(nD)]), sparse.hstack([-D1, Z(nD, nS), -sparse.eye(nD)])]
    b = np.concatenate([np.concatenate([st[1] for st in steps]), [-_floor(st[3]) for st in steps],
                        np.zeros(2 * nS + 2 * nD)])
    bounds = [st[2] for st in steps for _ in range(n)] + [(0, None)] * (nS + nD)
    A = sparse.vstack(rows).tocsr()
    c_time = np.r_[np.zeros(nW), np.ones(nS), np.zeros(nD)]
    r1 = linprog(c_time, A_ub=A, b_ub=b, bounds=bounds, method="highs")
    if not r1.success:
        raise RuntimeError(f"temporal LP failed: {r1.message}")
    # lexicographic: hold time roughness at its optimum, then even out neighbours
    A2 = sparse.vstack([A, sparse.csr_matrix(c_time)])
    r2 = linprog(np.r_[np.zeros(nW + nS), np.ones(nD)], A_ub=A2, b_ub=np.r_[b, r1.fun + 1e-9 * max(1.0, r1.fun)],
                 bounds=bounds, method="highs")
    x = (r2 if r2.success else r1).x[:nW].reshape(T, n)
    return np.array([_to_theta(x[t], ps[t], field.width) for t in range(T)])


def lp_lookup(field, sun, f_cap=0.0, max_angle=60, step=0.5):
    """The LP authors' deployment form: solve once per PSZA on a grid, then interpolate (the LP ignores weather, so its
    angles depend on PSZA only). Grid points where step 1 leaves no feasible LP fall back to the nearest solved one."""
    grid = np.arange(-90.0, 90.0 + 1e-9, step)
    table = np.full((len(grid), field.n), np.nan)
    for g, p in enumerate(grid):
        try:
            table[g] = solve_step(field, p, f_cap, max_angle)
        except RuntimeError:
            pass
    ok = ~np.isnan(table[:, 0])
    ps = sun.psza.to_numpy()
    return np.column_stack([np.interp(ps, grid[ok], table[ok, i]) for i in range(field.n)])
