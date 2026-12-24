"""Plate FEM with first-order shear deformation theory (Mindlin), MITC4 quadrilaterals.

Replaces the ANSYS step of the paper. DOFs per node: w, bx, by with u = z*bx, v = z*by,
so gamma_xz = w,x + bx. The MITC4 interpolation of the shear strains avoids shear locking.
"""
from dataclasses import dataclass
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


@dataclass(frozen=True)
class Material:
    """Orthotropic lamina; the 1-axis is at angle_deg from x towards y."""
    E1: float
    E2: float
    G12: float
    nu12: float
    rho: float
    angle_deg: float = 0.0

    @staticmethod
    def isotropic(E, nu, rho):
        return Material(E, E, E / (2 * (1 + nu)), nu, rho)

    def plane_stress(self):
        nu21 = self.nu12 * self.E2 / self.E1
        d = 1 - self.nu12 * nu21
        Q = np.array([[self.E1 / d, self.nu12 * self.E2 / d, 0],
                      [self.nu12 * self.E2 / d, self.E2 / d, 0],
                      [0, 0, self.G12]])
        a = np.radians(self.angle_deg)
        c, s = np.cos(a), np.sin(a)
        # engineering strains: (x, y) -> material axes
        T = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s],
                      [-2 * c * s, 2 * c * s, c * c - s * s]])
        return T.T @ Q @ T


@dataclass
class Modes:
    omega: np.ndarray    # (nm,) rad/s
    phi: np.ndarray      # (n_nodes, nm) transverse displacement of mass-normalised modes
    nodes: np.ndarray    # (n_nodes, 2)
    shape: tuple         # (nc+1, ns+1)
    mass: float

    @property
    def freq_hz(self):
        return self.omega / (2 * np.pi)


_SHEAR = 5.0 / 6.0
_G = 1 / np.sqrt(3)


def _shape(xi, eta):
    sx, sy = np.array([-1, 1, 1, -1.]), np.array([-1, -1, 1, 1.])
    N = 0.25 * (1 + sx * xi) * (1 + sy * eta)
    dN = 0.25 * np.array([sx * (1 + sy * eta), sy * (1 + sx * xi)])
    return N, dN


def _covariant_shear(xy, xi, eta):
    """Rows: gamma_xi, gamma_eta (covariant) at a point, from displacement interpolation."""
    N, dN = _shape(xi, eta)
    J = dN @ xy
    B = np.zeros((2, 12))
    B[:, 0::3] = dN
    B[:, 1::3] = J[:, [0]] * N
    B[:, 2::3] = J[:, [1]] * N
    return B


def element_matrices(xy, h, mat):
    Cb = mat.plane_stress() * h ** 3 / 12
    Cs = np.eye(2) * _SHEAR * mat.G12 * h
    K, M = np.zeros((12, 12)), np.zeros((12, 12))
    bot, top = _covariant_shear(xy, 0, -1)[0], _covariant_shear(xy, 0, 1)[0]
    left, right = _covariant_shear(xy, -1, 0)[1], _covariant_shear(xy, 1, 0)[1]
    for xi in (-_G, _G):
        for eta in (-_G, _G):
            N, dN = _shape(xi, eta)
            J = dN @ xy
            det = np.linalg.det(J)
            iJ = np.linalg.inv(J)
            dx = iJ @ dN
            Bb = np.zeros((3, 12))
            Bb[0, 1::3], Bb[1, 2::3] = dx[0], dx[1]
            Bb[2, 1::3], Bb[2, 2::3] = dx[1], dx[0]
            Bs = iJ @ np.array([0.5 * (1 - eta) * bot + 0.5 * (1 + eta) * top,
                                0.5 * (1 - xi) * left + 0.5 * (1 + xi) * right])
            K += (Bb.T @ Cb @ Bb + Bs.T @ Cs @ Bs) * det
            for d, m in ((0, h), (1, h ** 3 / 12), (2, h ** 3 / 12)):
                M[d::3, d::3] += mat.rho * m * np.outer(N, N) * det
    return K, M


def cantilever_modes(planform, material, thickness, nc=20, ns=35, n_modes=6):
    """Modes of a plate clamped at y = 0. thickness: number, or function(x/c, y/span)."""
    grid = planform.grid(nc, ns)
    nodes = grid.reshape(-1, 2)
    idx = np.arange((nc + 1) * (ns + 1)).reshape(nc + 1, ns + 1)
    rows, cols, kv, mv = [], [], [], []
    for i in range(nc):
        for j in range(ns):
            en = np.array([idx[i, j], idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]])
            h = thickness((i + .5) / nc, (j + .5) / ns) if callable(thickness) else thickness
            K, M = element_matrices(nodes[en], h, material)
            dof = (3 * en[:, None] + np.arange(3)).ravel()
            rows.append(np.repeat(dof, 12)); cols.append(np.tile(dof, 12))
            kv.append(K.ravel()); mv.append(M.ravel())
    n = 3 * len(nodes)
    ij = (np.concatenate(rows), np.concatenate(cols))
    K = sp.csc_matrix((np.concatenate(kv), ij), (n, n))
    M = sp.csc_matrix((np.concatenate(mv), ij), (n, n))
    rigid = np.zeros(n); rigid[0::3] = 1
    mass = rigid @ M @ rigid
    clamped = (3 * idx[:, 0][:, None] + np.arange(3)).ravel()
    free = np.setdiff1d(np.arange(n), clamped)
    lam, vec = spla.eigsh(K[free][:, free], n_modes, M[free][:, free], sigma=0.0)
    order = np.argsort(lam)
    full = np.zeros((n, n_modes))
    full[free] = vec[:, order]                      # eigsh returns M-orthonormal vectors
    phi = full[0::3]
    # sign convention: trailing-edge tip moves up
    phi = phi * np.where(phi[idx[-1, -1]] < 0, -1.0, 1.0)
    return Modes(np.sqrt(lam[order]), phi, nodes, (nc + 1, ns + 1), mass)
