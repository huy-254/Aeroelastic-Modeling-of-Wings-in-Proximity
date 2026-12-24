"""Analytical reference solutions."""
import numpy as np
from scipy.special import hankel2


def theodorsen(k):
    h0, h1 = hankel2(0, k), hankel2(1, k)
    return h1 / (h1 + 1j * h0)


def theodorsen_loads(k, a, h_b, alpha):
    """Complex CL (up) and CM (nose up, about the axis at a*b aft of mid-chord).

    h_b: plunge amplitude (up)/b, alpha: nose-up pitch amplitude; time factor exp(i k U t/b).
    """
    s, C = 1j * k, theodorsen(k)
    w = alpha - s * h_b + (.5 - a) * s * alpha           # downwash at 3/4 chord, / U
    cl = np.pi * (-s ** 2 * h_b + s * alpha - a * s ** 2 * alpha) + 2 * np.pi * C * w
    cm = .5 * (np.pi * (-a * s ** 2 * h_b - (.5 - a) * s * alpha
                        - (1 / 8 + a ** 2) * s ** 2 * alpha) + 2 * np.pi * (a + .5) * C * w)
    return cl, cm
