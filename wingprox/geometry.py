"""Wing planforms, structured grids and biplane placement."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Planform:
    """Trapezoid. x: chordwise (flow), y: along the wing from the clamped root."""
    root_chord: float
    tip_chord: float
    span: float
    tip_le_x: float = 0.0       # x of the tip leading edge

    @staticmethod
    def swept(chord, aspect_ratio, sweep_deg=0.0):
        """Constant chord wing sheared backward: span and area stay constant (Fig. 10a)."""
        span = aspect_ratio * chord
        return Planform(chord, chord, span, span * np.tan(np.radians(sweep_deg)))

    def grid(self, nc, ns):
        """(nc+1, ns+1, 2) array of in-plane node coordinates."""
        xi, eta = np.meshgrid(np.linspace(0, 1, nc + 1), np.linspace(0, 1, ns + 1),
                              indexing="ij")
        chord = self.root_chord + (self.tip_chord - self.root_chord) * eta
        return np.stack([self.tip_le_x * eta + xi * chord, self.span * eta], axis=-1)


@dataclass(frozen=True)
class Placement:
    """Rigid position of one wing: offset of its root leading edge, and dihedral."""
    dx: float = 0.0
    dz: float = 0.0
    dihedral_deg: float = 0.0

    @property
    def normal(self):
        a = np.radians(self.dihedral_deg)
        return np.array([0.0, -np.sin(a), np.cos(a)])

    def to_3d(self, grid2d):
        a = np.radians(self.dihedral_deg)
        x, y = grid2d[..., 0], grid2d[..., 1]
        return np.stack([x + self.dx, y * np.cos(a), y * np.sin(a) + self.dz], axis=-1)


def single(dihedral_deg=0.0):
    return [Placement(0.0, 0.0, dihedral_deg)]


def biplane(gap, stagger=0.0, dihedral_deg=0.0):
    """[lower, upper]. Positive stagger: upper wing forward (upstream) of the lower (Fig. 10d)."""
    return [Placement(0.0, 0.0, dihedral_deg), Placement(-stagger, gap, dihedral_deg)]
