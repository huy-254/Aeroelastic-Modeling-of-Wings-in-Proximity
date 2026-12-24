"""Linearised UVLM flutter solver (flat prescribed wake, small motion).

With x ~ z^n, z = exp(p dt), the wake row m carries z^-m times the trailing-edge
circulation, so the wake folds into the influence matrix and each evaluation is one dense
solve. It gives in seconds what the time-domain solver needs many runs for, and plays the
role of the DHM/V-g check of the paper (it is NOT a doublet-hybrid code).
"""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import root
from .uvlm import build_lattice, ring_corners, ring_influence


class LinearAero:
    """Modal aerodynamic forces of all wings for unit speed and density."""

    def __init__(self, model):
        self.m = m = model
        nc, ns, nw = m.nc, m.ns, len(m.placements)
        self.dt1 = m.chord / nc                          # dt * U
        nm = m.modes.phi.shape[1]
        self.nq = nq = nw * nm
        lats = [build_lattice(p.to_3d(m.aero_grid)) for p in m.placements]
        P = np.concatenate([l.colloc.reshape(-1, 3) for l in lats])
        N = np.concatenate([l.normal.reshape(-1, 3) for l in lats])
        npan = nc * ns
        self.A = np.empty((nw * npan,) * 2)
        self.W = np.empty((nw * npan, nw * ns, m.n_wake))
        self.slope, self.disp = np.zeros((2, nw * npan, nq))
        self.Fs, self.Fu = np.zeros((2, nq, nw * npan))
        self.dGc = np.zeros((nw * npan,) * 2)            # U dGamma/dx operator
        self.te = np.concatenate([k * npan + (nc - 1) * ns + np.arange(ns) for k in range(nw)])
        step = np.array([self.dt1, 0, 0])
        for k, lat in enumerate(lats):
            s, q = slice(k * npan, (k + 1) * npan), slice(k * nm, (k + 1) * nm)
            self.A[:, s] = np.einsum("prk,pk->pr",
                                     ring_influence(P, ring_corners(lat.rings), m.mirror), N)
            te = lat.rings[-1]
            wake = te + np.arange(m.n_wake + 1)[:, None, None] * step
            v = np.einsum("prk,pk->pr", ring_influence(P, ring_corners(wake), m.mirror), N)
            self.W[:, k * ns:(k + 1) * ns] = v.reshape(-1, m.n_wake, ns).transpose(0, 2, 1)
            # normal displacement of ring nodes -> value and x-slope at the ring centre
            Z = m.transfer.aero.reshape(nc + 1, ns + 1, nm)
            R = Z.copy()
            R[:-1] += .25 * (Z[1:] - Z[:-1]); R[-1] += .25 * (Z[-1] - Z[-2])
            d1, d2 = R[1:, 1:] - R[:-1, :-1], R[:-1, 1:] - R[1:, :-1]
            self.slope[s, q] = (.5 * (d1 - d2) * lat.dual_c[..., :1]
                                + .5 * (d1 + d2) * lat.dual_s[..., :1]).reshape(npan, nm)
            self.disp[s, q] = (.25 * (R[1:, 1:] + R[:-1, :-1] + R[:-1, 1:] + R[1:, :-1])
                               ).reshape(npan, nm)
            D = np.eye(npan) - np.eye(npan, k=-ns)
            self.dGc[s, s] = D * lat.dual_c[..., 0].reshape(-1, 1)
            D2 = np.zeros((npan, npan))                  # spanwise part (tapered panels only)
            for i in range(nc):
                r = slice(i * ns, (i + 1) * ns)
                D2[r, r] = .5 * (np.eye(ns, k=1) - np.eye(ns, k=-1))
            self.dGc[s, s] += D2 * lat.dual_s[..., 0].reshape(-1, 1)
            a = lat.area.reshape(-1)
            self.Fs[q, s] = m.transfer.steady.T * a
            self.Fu[q, s] = m.transfer.unsteady.T * a

    def forces(self, s1, ddt="backward"):
        """(Hq, Hv): f = rho (U^2 Hq q + U Hv qdot), at s1 = p/U."""
        z = np.exp(s1 * self.dt1)
        A = self.A.astype(complex)
        A[:, self.te] += self.W @ z ** -np.arange(1, self.m.n_wake + 1)
        # flow tangency: A G + U.n' - qdot.n = 0 with n' = -slope
        G = np.linalg.solve(A, np.concatenate([self.slope, self.disp], axis=1))
        rate = (1 - 1 / z) / self.dt1 if ddt == "backward" else s1
        H = self.Fs @ (self.dGc @ G) + rate * (self.Fu @ G)
        return H[:, :self.nq], H[:, self.nq:]


@dataclass
class Root:
    p: complex
    @property
    def freq_hz(self): return abs(self.p.imag) / (2 * np.pi)
    @property
    def damping(self): return self.p.real / abs(self.p)      # > 0: unstable


class FlutterSolver:
    """scheme: "continuous" (converged coupling), or "loose": loads frozen over each step
    exactly as in the time-domain solver / Sec. 2.1, including its half-step lag."""

    def __init__(self, model, scheme="continuous", ddt=None):
        self.m, self.scheme = model, scheme
        self.aero = LinearAero(model)
        self.ddt = ddt or ("backward" if scheme == "loose" else "exact")
        self.om = np.tile(model.modes.omega, len(model.placements))
        self.c = 2 * model.zeta * self.om

    def _eigs(self, p, U):
        m, n = self.m, len(self.om)
        Hq, Hv = self.aero.forces(p / U, self.ddt)
        r = m.rho * m.pg_factor
        F = np.hstack([r * U * U * Hq, r * U * Hv])
        if self.scheme == "continuous":
            A = np.block([[np.zeros((n, n)), np.eye(n)], [-np.diag(self.om ** 2), -np.diag(self.c)]])
            lam, vec = np.linalg.eig(A + np.vstack([np.zeros((n, 2 * n)), F]))
        else:
            Ad, Bd = zoh(self.om, self.c, m.dt(U))
            z, vec = np.linalg.eig(Ad + Bd @ F)
            lam = np.log(z) / m.dt(U)
        return lam, vec

    def track(self, speeds, max_iter=20):
        """Follow every oscillatory root from the first (low) speed. (nU, nq) complex."""
        out = np.zeros((len(speeds), len(self.om)), complex)
        guess = 1j * self.om.astype(complex)
        # split identical wings so that symmetric/antisymmetric branches both get followed
        vecs = [None] * len(guess)
        if len(self.m.placements) == 2:
            nm = len(guess) // 2
            for k in range(nm):
                for w, sg in ((0, 1), (1, -1)):
                    v = np.zeros(2 * len(guess), complex)
                    v[k], v[k + nm] = 1, sg
                    v[len(guess):] = 1j * self.om * v[:len(guess)]
                    vecs[k + w * nm] = v / np.linalg.norm(v)
        for iu, U in enumerate(speeds):
            for r in range(len(guess)):
                p, v = guess[r], vecs[r]
                for _ in range(max_iter):
                    lam, vec = self._eigs(p, U)
                    cost = np.abs(lam - p) / max(abs(p), 1.0)
                    if v is not None:
                        cost = cost + .3 * (1 - np.abs(v.conj() @ vec))
                    i = np.argmin(cost)
                    done = abs(lam[i] - p) < 1e-5 * abs(p) + 1e-9
                    p, v = lam[i], vec[:, i]
                    if done:
                        break
                guess[r], vecs[r] = p, v
            out[iu] = guess
        return out

    def vg(self, k_red):
        """V-g sweep. k_red: decreasing reduced frequencies omega*b/U (b = half chord).

        Neutral motion with fictitious structural damping g needs
        (1+ig) Om^2 q = w^2 [I + rho/s^2 (Hq + i s Hv)] q, s = w/U.
        Returns U, omega, g of shape (nk, nq), sorted into continuous branches.
        """
        from scipy.optimize import linear_sum_assignment
        n, r = len(self.om), self.m.rho * self.m.pg_factor
        U, W, g = np.full((3, len(k_red), n), np.nan)
        prev = None
        for i, k in enumerate(k_red):
            s = k / (self.m.chord / 2)
            Hq, Hv = self.aero.forces(1j * s, "exact")
            mu, vec = np.linalg.eig((np.eye(n) + r / s ** 2 * (Hq + 1j * s * Hv))
                                    / self.om[:, None] ** 2)
            if prev is not None:
                cost = (np.abs(np.log(mu[None, :] / prev[0][:, None]))
                        + 1 - np.abs(prev[1].conj().T @ vec))
                o = linear_sum_assignment(cost)[1]
                mu, vec = mu[o], vec[:, o]
            prev = mu, vec
            ok = mu.real > 0                             # mu = (1+ig)/w^2
            W[i, ok] = 1 / np.sqrt(mu.real[ok])
            g[i, ok] = mu.imag[ok] / mu.real[ok]
            U[i] = W[i] / s
        return U, W, g

    def flutter(self, umax=np.inf, k_red=None):
        """Lowest flutter point (U, Root, mode vector), or None.

        Brackets come from the V-g sweep; each one is then refined on the actual
        eigenvalue problem, so scheme, ddt and zeta are all honoured.
        """
        k_red = np.geomspace(3.0, 0.04, 90) if k_red is None else k_red
        U, W, g = self.vg(k_red)
        g = g - 2 * self.m.zeta
        found = []
        for r in range(g.shape[1]):
            for i in np.nonzero((g[:-1, r] < 0) & (g[1:, r] >= 0))[0]:
                t = -g[i, r] / (g[i + 1, r] - g[i, r])
                found.append((U[i, r] + t * (U[i + 1, r] - U[i, r]),
                              W[i, r] + t * (W[i + 1, r] - W[i, r])))
        for U0, w0 in sorted(found):
            if U0 > umax:
                break
            keep = {}

            def residual(x):
                p = 1j * x[1] * w0
                lam, vec = self._eigs(p, x[0] * U0)
                j = np.argmin(np.abs(lam - p))
                keep["v"] = vec[:len(self.om), j]
                e = (lam[j] - p) / w0
                return [e.real, e.imag]
            sol = root(residual, [1.0, 1.0], tol=1e-8)
            if sol.success and abs(sol.x[0] - 1) < .3:
                return sol.x[0] * U0, Root(1j * sol.x[1] * w0), keep["v"]
        return None


def zoh(om, c, dt):
    """Exact update of q'' + c q' + om^2 q = f over dt for constant f."""
    from scipy.linalg import expm
    n = len(om)
    M = np.zeros((3 * n, 3 * n))
    I = np.arange(n)
    M[I, n + I] = 1; M[n + I, I] = -om ** 2; M[n + I, n + I] = -c; M[n + I, 2 * n + I] = 1
    E = expm(M * dt)
    return E[:2 * n, :2 * n], E[:2 * n, 2 * n:]
