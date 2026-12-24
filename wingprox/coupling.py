"""Nearest-neighbour transfer between structural and aerodynamic grids (Eqs. 1-4)."""
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree


@dataclass
class Coupling:
    """Modal matrices of one wing.

    aero:   (n_aero_nodes, nm) normal displacement of the aerodynamic nodes, Ga*phi
    steady: (n_panels, nm) at the points loaded by the steady pressure, Gc*phi
    unsteady: (n_panels, nm) at the points loaded by rho*dGamma/dt, Gc*phi
    """
    aero: np.ndarray
    steady: np.ndarray
    unsteady: np.ndarray


def _bilinear(modes, pts):
    """Shape-function interpolation on the structured grid (reference for nearest-neighbour)."""
    nc, ns = modes.shape[0] - 1, modes.shape[1] - 1
    g = modes.nodes.reshape(nc + 1, ns + 1, 2)
    eta = pts[:, 1] / g[0, -1, 1]
    le = g[0, 0, 0] + eta * (g[0, -1, 0] - g[0, 0, 0])
    te = g[-1, 0, 0] + eta * (g[-1, -1, 0] - g[-1, 0, 0])
    a, b = (pts[:, 0] - le) / (te - le) * nc, eta * ns
    i = np.clip(a.astype(int), 0, nc - 1); j = np.clip(b.astype(int), 0, ns - 1)
    s, t = (a - i)[:, None], (b - j)[:, None]
    phi = modes.phi.reshape(nc + 1, ns + 1, -1)
    return ((1 - s) * (1 - t) * phi[i, j] + s * (1 - t) * phi[i + 1, j]
            + (1 - s) * t * phi[i, j + 1] + s * t * phi[i + 1, j + 1])


def build_coupling(modes, aero_grid, load_point="consistent", transfer="nearest"):
    """aero_grid: (nc+1, ns+1, 2) in-plane coordinates of the undeformed aerodynamic nodes.

    load_point
      "consistent": steady load on the bound vortex (panel quarter chord) and
                    rho*dGamma/dt at the ring centre, where each is physically centred.
      "centre":     everything at the panel centre.
      "colloc":     everything at the collocation point (literal reading of the paper).
    """
    def panel_point(f):
        p = aero_grid[:-1] + f * (aero_grid[1:] - aero_grid[:-1])
        return (0.5 * (p[:, 1:] + p[:, :-1])).reshape(-1, 2)

    fs, fu = {"consistent": (.25, .75), "centre": (.5, .5), "colloc": (.75, .75)}[load_point]
    if transfer == "nearest":
        tree = cKDTree(modes.nodes)
        get = lambda pts: modes.phi[tree.query(pts)[1]]
    elif transfer == "bilinear":
        get = lambda pts: _bilinear(modes, pts)
    else:
        raise ValueError(transfer)
    return Coupling(get(aero_grid.reshape(-1, 2)), get(panel_point(fs)), get(panel_point(fu)))
