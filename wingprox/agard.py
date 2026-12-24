"""AGARD 445.6 weakened wing no. 3 as a plate of variable thickness.

The paper gives only the planform; material and air data are the commonly published ones
(Yates, AGARD R-765, and the orthotropic FE models based on it). The thickness ordinates
are NACA 65A006 values scaled by 4/6, an approximation of 65A004. The mass (1.6989 kg in
the paper) and the measured frequencies check these inputs independently.
"""
import numpy as np
from .fem import Material
from .geometry import Planform, single
from .model import build

PLANFORM = Planform(0.5578, 0.3682, 0.762, 0.762 + 0.25 * (0.5578 - 0.3682))
MATERIAL = Material(E1=3.1511e9, E2=0.4162e9, G12=0.4392e9, nu12=0.31, rho=381.98,
                    angle_deg=45.0)     # grain along the 45 deg quarter-chord line
MACH, RHO_AIR = 0.499, 0.4278
MEASURED_HZ = (9.60, 38.10, 50.70, 98.50)
MASS_PAPER, VOLUME_PAPER, F_ALPHA = 1.6989, 0.13, 39.4

_X = np.array([0, .5, .75, 1.25, 2.5, 5, 7.5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60,
               65, 70, 75, 80, 85, 90, 95, 100]) / 100
_Y6 = np.array([0, .464, .563, .718, .981, 1.313, 1.591, 1.824, 2.194, 2.474, 2.687, 2.842,
                2.945, 2.996, 2.992, 2.925, 2.793, 2.602, 2.364, 2.087, 1.775, 1.437, 1.083,
                .727, .370, .013]) / 100


def thickness(xc, eta):
    chord = PLANFORM.root_chord + (PLANFORM.tip_chord - PLANFORM.root_chord) * eta
    return 2 * np.interp(xc, _X, _Y6) * (4 / 6) * chord


def model(**kw):
    kw = {"rho": RHO_AIR, "pg_factor": 1 / np.sqrt(1 - MACH ** 2), "n_modes": 4,
          "struct": (30, 35)} | kw
    return build(PLANFORM, single(), MATERIAL, thickness, **kw)


def flutter_index(U):
    mu = MASS_PAPER / (RHO_AIR * VOLUME_PAPER)
    return U / (.5 * PLANFORM.root_chord * 2 * np.pi * F_ALPHA * np.sqrt(mu))
