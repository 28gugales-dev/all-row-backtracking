"""Cell-level single-diode check of the sectioned rungs in `shading.beam_multiplier`.

A module in 1P portrait sees the inter-row shadow as a band climbing its lower edge. Every cell is a single-diode
cell with reverse-bias breakdown (pvlib `bishop88`); a covered cell keeps the diffuse share of its light. Cells in a
substring are in series, a bypass diode clamps each substring, and in a half-cut module the top and bottom halves of
each substring are in parallel. The band spans the module's whole width, so the 3 substrings are identical and the
bypass diodes never help (they only conduct when the whole module is lost).

  1p_fullcut_sd: 72 full cells, 6 columns x 12 rows (each substring = 2 columns x 12 rows in series).
  1p_halfcut_sd: 144 half cells, 6 columns x 24 rows; each substring's bottom 12 rows in parallel with its top 12.

Cell parameters: Jinko JKM400M-72L from the CEC database, split per cell (half-cells: half the current, twice the
resistance). shortcut: cells at 25 C and ideal isotropic diffuse on covered cells; add cell temperature before claiming
absolute power, not needed for the shaded/unshaded ratio used here.
"""
from functools import lru_cache

import numpy as np
from pvlib import pvsystem
from pvlib.singlediode import bishop88
from scipy.interpolate import RegularGridInterpolator

ROWS = {"1p_fullcut_sd": 12, "1p_halfcut_sd": 24}
F = np.linspace(0, 1, 241)               # band depth / module height; 10 steps per half-cell row
D = np.linspace(0, 1, 11)                # diffuse share of plane-of-array light
G = np.array([25, 50, 100, 200, 400, 700, 1000.0])
C = np.linspace(0, 1, 11)                # coverage of the one partly covered cell row (F's step aligns with it)
# shortcut: that row's coverage is rounded to 0.1 (visible as small steps for full-cut, < 1 % of module height);
# refine C and F together if a result ever depends on it.
BREAKDOWN = dict(breakdown_factor=2e-3, breakdown_voltage=-15.0, breakdown_exp=3.0)
RSH_SCALE = 1.0                          # shunt-resistance multiplier (PREREG Part 12 sensitivity)


def _cell(half):
    m = pvsystem.retrieve_sam("CECMod")["Jinko_Solar__Co___Ltd_JKM400M_72L"]
    k = 2 if half else 1
    vth = m.a_ref / m.N_s
    return m.I_L_ref / k, m.I_o_ref / k, m.R_s / m.N_s * k, m.R_sh_ref / m.N_s * k * RSH_SCALE, vth


def _v_of_i(il, cell, cur):
    """Cell voltage at each current in `cur` for photocurrent `il` (parametric bishop88 curve, inverted)."""
    _, io, rs, rsh, vth = cell
    lo = BREAKDOWN["breakdown_voltage"] * 0.999         # just above breakdown, where the diode term blows up
    vd = np.concatenate([np.linspace(lo, 0, 600), np.linspace(0, 0.8, 600)[1:]])
    i, v, _ = bishop88(vd, il, io, rs, rsh, vth, **BREAKDOWN)
    order = np.argsort(i)
    return np.interp(cur, i[order], v[order])


def _table(electrical):
    half = electrical == "1p_halfcut_sd"
    rows_per_string = 12
    cell = _cell(half)
    out = np.empty((len(F), len(D), len(G)))
    for gi, g in enumerate(G):
        for di, d in enumerate(D):
            il = lambda c: cell[0] * g / 1000 * (1 - c * (1 - d))
            cur = np.linspace(0, il(0) * 1.0001, 3000)
            vc = np.array([_v_of_i(il(c), cell, cur) for c in C])            # [coverage, current]
            for fi, f in enumerate(F):
                depth = f * ROWS[electrical]                                  # covered cell rows from the edge
                cov = np.clip(depth - np.arange(ROWS[electrical]), 0, 1)
                idx = np.rint(cov * 10).astype(int)
                strings = [idx[:rows_per_string], idx[rows_per_string:]] if half else [idx]
                v_str = [2 * vc[s].sum(axis=0) for s in strings]             # 2 columns per substring
                if half:                                                       # halves in parallel: add currents at V
                    vgrid = np.linspace(0, max(vs[0] for vs in v_str), 2000)
                    i_tot = sum(np.interp(vgrid, vs[::-1], cur[::-1], left=cur[-1], right=0) for vs in v_str)
                    p = (vgrid * i_tot).max()
                else:
                    p = (v_str[0] * cur).max()
                out[fi, di, gi] = max(p, 0)
            out[:, di, gi] /= out[0, di, gi]
    return out


@lru_cache(maxsize=None)
def _interp(electrical):
    return RegularGridInterpolator((F, D, G), _table(electrical))


def multiplier(f, beam, rest, electrical):
    """Fraction of total (beam + diffuse) power kept at shaded fraction f, from the cell-level model."""
    tot = beam + rest
    d = np.divide(rest, tot, out=np.ones_like(tot), where=tot > 0)
    pts = np.stack(np.broadcast_arrays(np.clip(f, 0, 1), np.clip(d, 0, 1), np.clip(tot, G[0], G[-1])), axis=-1)
    return _interp(electrical)(pts)
