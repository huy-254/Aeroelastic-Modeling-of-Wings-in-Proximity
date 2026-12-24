"""Aeroelastic model definition shared by the linear and the time-domain solvers."""
from dataclasses import dataclass
import numpy as np
from . import fem, geometry, coupling


@dataclass
class Model:
    planform: geometry.Planform
    placements: list               # one Placement per wing
    modes: fem.Modes
    aero_grid: np.ndarray
    transfer: coupling.Coupling
    rho: float = 1.225             # not given in the paper: sea-level ISA assumed
    zeta: float = 0.0              # structural modal damping: not given in the paper
    mirror: bool = False           # symmetry plane at the wing root
    pg_factor: float = 1.0         # Prandtl-Glauert multiplier on the loads (Eq. 12)
    wake_chords: float = 10.0

    @property
    def nc(self): return self.aero_grid.shape[0] - 1
    @property
    def ns(self): return self.aero_grid.shape[1] - 1
    @property
    def chord(self): return self.planform.root_chord
    @property
    def n_wake(self): return int(round(self.wake_chords * self.nc))

    def dt(self, U):
        """dt = (1/Nc)(c/U)."""
        return self.chord / (self.nc * U)


def build(planform, placements, material, thickness, struct=(20, 35), aero=(8, 12),
          n_modes=6, load_point="consistent", transfer="nearest", modes=None, **kw):
    if modes is None:
        modes = fem.cantilever_modes(planform, material, thickness, *struct, n_modes)
    grid = planform.grid(*aero)
    return Model(planform, placements, modes, grid,
                 coupling.build_coupling(modes, grid, load_point, transfer), **kw)


# Table 2
CHORD, THICKNESS = 0.425, 0.002
ALUMINIUM = fem.Material.isotropic(70e9, 0.3, 2700.0)
_modes_cache = {}


def paper_wing(aspect_ratio=2.5, sweep_deg=0.0, placements=None, struct=(20, 35),
               n_modes=6, **kw):
    """The plate wing of Table 2 (single wing by default)."""
    pf = geometry.Planform.swept(CHORD, aspect_ratio, sweep_deg)
    key = (pf, struct, n_modes)
    if key not in _modes_cache:
        _modes_cache[key] = fem.cantilever_modes(pf, ALUMINIUM, THICKNESS, *struct, n_modes)
    return build(pf, placements or geometry.single(), ALUMINIUM, THICKNESS,
                 modes=_modes_cache[key], **kw)
