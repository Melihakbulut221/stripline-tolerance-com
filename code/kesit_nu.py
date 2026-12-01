"""Quasi-static 2-D cross-section solver on a NON-UNIFORM tensor grid, for tolerance studies.

Same physics as fext_makale/deneyler/kesit_an.py (layered, uniaxially anisotropic dielectric,
finite-volume 5-point stencil, exact permittivity sensitivities), but every material and conductor
boundary lies on a grid line, so the outputs vary smoothly with continuous geometry parameters.

Grid topology is fixed by a template: each segment between consecutive break points gets a fixed
number of cells, clustered towards both ends. A sample moves the break points; the cell counts do
not change, so C, L, R are smooth functions of the geometry (no staircase jumps).

Conductance of an x-edge between nodes (j, i) and (j, i+1) of length hx_i:
    g = [eps(j-1, i) * hy_{j-1} / 2 + eps(j, i) * hy_j / 2] / hx_i       (eps outside the domain = 0)
and symmetrically for y-edges. C is linear in the cell permittivities, so the energy sensitivities
dC/d eps_(material, axis) satisfy sum eps * dC/deps = C exactly (Euler).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

E0 = 8.8541878128e-12
MU0 = 4e-7 * np.pi


def cluster(n, beta=2.2):
    """n cells on [0, 1], fine at both ends (tanh stretching); beta=0 -> uniform."""
    u = np.linspace(-1.0, 1.0, n + 1)
    if beta == 0:
        return 0.5 * (u + 1)
    return 0.5 * (np.tanh(beta * u) / np.tanh(beta) + 1)


def axis(points, counts, beta=2.2):
    """Node coordinates through sorted break points with a fixed cell count per segment."""
    pts = np.asarray(points, float)
    assert np.all(np.diff(pts) > 0), pts
    out = [pts[:1]]
    for a, b, n in zip(pts[:-1], pts[1:], counts):
        out.append(a + (b - a) * cluster(n, beta)[1:])
    return np.concatenate(out)


def counts_for(points, h_fine, h_max, beta=2.2):
    """Cell count per segment so that the smallest cell is about h_fine and none exceeds h_max."""
    c = []
    for a, b in zip(points[:-1], points[1:]):
        L = b - a
        n = max(2, int(np.ceil(L / h_max)))
        while n < 4000:
            x = cluster(n, beta)
            if (L * np.diff(x)).min() <= h_fine * 1.0001 and (L * np.diff(x)).max() <= h_max:
                break
            n += 1
        c.append(n)
    return c


def _pad(e):
    p = np.zeros((e.shape[0] + 2, e.shape[1] + 2))
    p[1:-1, 1:-1] = e
    return p


def edge_g(ex_cell, ey_cell, xs, ys):
    """Edge conductances (per eps0) for x-edges (ny, nx-1) and y-edges (ny-1, nx)."""
    hx, hy = np.diff(xs), np.diff(ys)
    hyp = np.concatenate([[0.0], hy, [0.0]])             # padded cell heights
    hxp = np.concatenate([[0.0], hx, [0.0]])
    px, py = _pad(ex_cell), _pad(ey_cell)
    # x-edge (j, i): cells (j-1, i) and (j, i)  -> padded rows j and j+1, column i+1
    gx = (px[:-1, 1:-1] * hyp[:-1, None] / 2 + px[1:, 1:-1] * hyp[1:, None] / 2) / hx[None, :]
    gy = (py[1:-1, :-1] * hxp[None, :-1] / 2 + py[1:-1, 1:] * hxp[None, 1:] / 2) / hy[:, None]
    return gx, gy


def laplacian(gx, gy):
    ny, nx = gy.shape[0] + 1, gx.shape[1] + 1
    idx = np.arange(ny * nx).reshape(ny, nx)
    rows, cols, vals = [], [], []
    for a, b, w in ((idx[:, :-1].ravel(), idx[:, 1:].ravel(), gx.ravel()),
                    (idx[:-1, :].ravel(), idx[1:, :].ravel(), gy.ravel())):
        rows += [a, b, a, b]; cols += [a, b, b, a]; vals += [w, w, -w, -w]
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                         shape=(ny * nx, ny * nx))


def capacitance(ex_cell, ey_cell, xs, ys, fixed, conductors, return_phi=False):
    ny, nx = fixed.shape
    fi = np.flatnonzero(~fixed.ravel())
    gx, gy = edge_g(ex_cell, ey_cell, xs, ys)
    A = laplacian(gx, gy).tocsr()
    lu = spl.splu(A[fi][:, fi].tocsc())
    N = len(conductors)
    C = np.zeros((N, N))
    phis = []
    for j in range(N):
        phi = np.zeros(ny * nx)
        phi[conductors[j].ravel()] = 1.0
        phi[fi] = lu.solve(-(A[fi] @ phi))
        q = A @ phi
        for i in range(N):
            C[i, j] = E0 * q[conductors[i].ravel()].sum()
        phis.append(phi.reshape(ny, nx))
    C = 0.5 * (C + C.T)
    return (C, phis) if return_phi else C


def sens(ex_cell, ey_cell, xs, ys, fixed, conductors, labels):
    """C and exact dC/d eps for every (material label, axis)."""
    C, phis = capacitance(ex_cell, ey_cell, xs, ys, fixed, conductors, return_phi=True)
    N = len(conductors)
    out = {}
    for m in np.unique(labels):
        mask = (labels == m).astype(float)
        wx, wy = edge_g(mask, mask, xs, ys)          # d g / d eps_m for each edge
        Dx = np.zeros((N, N)); Dy = np.zeros((N, N))
        gxs = [p[:, 1:] - p[:, :-1] for p in phis]
        gys = [p[1:, :] - p[:-1, :] for p in phis]
        for i in range(N):
            for j in range(i, N):
                Dx[i, j] = Dx[j, i] = E0 * (wx * gxs[i] * gxs[j]).sum()
                Dy[i, j] = Dy[j, i] = E0 * (wy * gys[i] * gys[j]).sum()
        out[(int(m), "x")] = Dx
        out[(int(m), "y")] = Dy
    return C, out
