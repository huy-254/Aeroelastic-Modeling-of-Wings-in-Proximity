"""Vortex-ring lattice: Biot-Savart kernels, lattice geometry, panel loads (Eqs. 6-11)."""
from dataclasses import dataclass
import numpy as np
from numba import njit, prange

LAMB = 1.25643


@njit(fastmath=True, inline="always")
def _segment(px, py, pz, ax, ay, az, bx, by, bz, rc2):
    """Velocity at p of a unit-circulation segment a->b with core radius^2 rc2 (Eq. 11)."""
    r1x, r1y, r1z = px - ax, py - ay, pz - az
    r2x, r2y, r2z = px - bx, py - by, pz - bz
    cx = r1y * r2z - r1z * r2y
    cy = r1z * r2x - r1x * r2z
    cz = r1x * r2y - r1y * r2x
    n1 = np.sqrt(r1x * r1x + r1y * r1y + r1z * r1z)
    n2 = np.sqrt(r2x * r2x + r2y * r2y + r2z * r2z)
    l2 = (bx - ax) ** 2 + (by - ay) ** 2 + (bz - az) ** 2
    den = n1 * n2 * (cx * cx + cy * cy + cz * cz + l2 * rc2)
    if den < 1e-18 * l2 * l2 * l2 + 1e-300:       # point on the segment axis
        return 0.0, 0.0, 0.0
    k = (n1 + n2) * (n1 * n2 - (r1x * r2x + r1y * r2y + r1z * r2z)) / (4 * np.pi * den)
    return k * cx, k * cy, k * cz


@njit(parallel=True, fastmath=True, cache=True)
def ring_influence(P, C, mirror):
    """(np, nr, 3) velocity at P of unit rings with corners C[nr, 4, 3].

    mirror: add the image in the plane y = 0 (symmetry plane at the root).
    """
    out = np.zeros((P.shape[0], C.shape[0], 3))
    for i in prange(P.shape[0]):
        for r in range(C.shape[0]):
            for k in range(4):
                a, b = C[r, k], C[r, (k + 1) % 4]
                u, v, w = _segment(P[i, 0], P[i, 1], P[i, 2], a[0], a[1], a[2],
                                   b[0], b[1], b[2], 0.0)
                out[i, r, 0] += u; out[i, r, 1] += v; out[i, r, 2] += w
                if mirror:
                    u, v, w = _segment(P[i, 0], -P[i, 1], P[i, 2], a[0], a[1], a[2],
                                       b[0], b[1], b[2], 0.0)
                    out[i, r, 0] += u; out[i, r, 1] -= v; out[i, r, 2] += w
    return out


@njit(parallel=True, fastmath=True, cache=True)
def segments_velocity(P, A, B, G, rc2, mirror):
    """(np, 3) velocity at P of segments A->B with circulation G and core radius^2 rc2."""
    out = np.zeros((P.shape[0], 3))
    for i in prange(P.shape[0]):
        su = sv = sw = 0.0
        for s in range(A.shape[0]):
            u, v, w = _segment(P[i, 0], P[i, 1], P[i, 2], A[s, 0], A[s, 1], A[s, 2],
                               B[s, 0], B[s, 1], B[s, 2], rc2[s])
            su += G[s] * u; sv += G[s] * v; sw += G[s] * w
            if mirror:
                u, v, w = _segment(P[i, 0], -P[i, 1], P[i, 2], A[s, 0], A[s, 1], A[s, 2],
                                   B[s, 0], B[s, 1], B[s, 2], rc2[s])
                su += G[s] * u; sv -= G[s] * v; sw += G[s] * w
        out[i, 0], out[i, 1], out[i, 2] = su, sv, sw
    return out


def ring_corners(R):
    """Corners [n, 4, 3] ordered so that positive circulation gives lift along +normal."""
    return np.stack([R[:-1, :-1], R[:-1, 1:], R[1:, 1:], R[1:, :-1]], axis=2).reshape(-1, 4, 3)


def ring_nodes(X):
    """Ring lattice: panel nodes shifted a quarter panel downstream."""
    R = X.copy()
    R[:-1] += 0.25 * (X[1:] - X[:-1])
    R[-1] += 0.25 * (X[-1] - X[-2])
    return R


def lattice_segments(R, G):
    """Net segments of a ring lattice with nodes R (m+1, n+1, 3) and circulations G (m, n)."""
    m, n = G.shape
    span = np.zeros((m + 1, n)); span[:-1] += G; span[1:] -= G
    chord = np.zeros((m, n + 1)); chord[:, 1:] += G; chord[:, :-1] -= G
    A = np.concatenate([R[:, :-1].reshape(-1, 3), R[:-1].reshape(-1, 3)])
    B = np.concatenate([R[:, 1:].reshape(-1, 3), R[1:].reshape(-1, 3)])
    return A, B, np.concatenate([span.ravel(), chord.ravel()])


@dataclass
class Lattice:
    """Panel quantities of one wing; every array is (nc, ns, ...)."""
    rings: np.ndarray      # ring nodes (nc+1, ns+1, 3)
    colloc: np.ndarray     # ring centres = zero-normal-flow points
    normal: np.ndarray
    area: np.ndarray       # panel (not ring) area
    dual_c: np.ndarray     # grad(chordwise panel index), grad(spanwise panel index)
    dual_s: np.ndarray


def build_lattice(X):
    R = ring_nodes(X)
    d1, d2 = R[1:, 1:] - R[:-1, :-1], R[:-1, 1:] - R[1:, :-1]
    n = np.cross(d1, d2)
    n /= np.linalg.norm(n, axis=-1, keepdims=True)
    area = 0.5 * np.linalg.norm(np.cross(X[1:, 1:] - X[:-1, :-1],
                                         X[:-1, 1:] - X[1:, :-1]), axis=-1)
    ec, es = 0.5 * (d1 - d2), 0.5 * (d1 + d2)       # edge vectors through the ring centre
    det = np.einsum("ijk,ijk->ij", np.cross(ec, es), n)[..., None]
    return Lattice(R, 0.25 * (R[1:, 1:] + R[:-1, :-1] + R[:-1, 1:] + R[1:, :-1]),
                   n, area, np.cross(es, n) / det, np.cross(n, ec) / det)


def steady_pressure(lat, G, V, rho):
    """rho * V . grad(Gamma): the steady part of Eq. (8). V: relative flow at the panels."""
    dc = np.diff(G, axis=0, prepend=0.0)
    pad = np.pad(G, ((0, 0), (1, 1)))
    ds = 0.5 * (pad[:, 2:] - pad[:, :-2])
    grad = dc[..., None] * lat.dual_c + ds[..., None] * lat.dual_s
    return rho * np.einsum("ijk,ijk->ij", V, grad)
