"""Time marching: free-wake UVLM, optionally coupled to the modal structure.

Loose coupling as in Sec. 2.1: the loads are evaluated at the start of a step and held
over it. Adams' GSTIFF integrator is replaced by the exact solution of the modal equations
for a load constant over the step, so the structure adds no integration error.
"""
from dataclasses import dataclass, field
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from .uvlm import (LAMB, build_lattice, lattice_segments, ring_corners, ring_influence,
                   segments_velocity, steady_pressure)
from .linear import zoh


@dataclass
class WakeOptions:
    free: bool = True
    # The paper gives none of the next three values.
    core0: float = 0.02           # initial core radius r_c0 / chord
    squire: float = 1e-4          # a1 in Eq. (10)
    nu: float = 1.5e-5            # kinematic viscosity


@dataclass
class Result:
    t: np.ndarray
    q: np.ndarray                 # (nt, nw, nm)
    tip: np.ndarray               # trailing-edge tip normal displacement (nt, nw), m
    force: np.ndarray             # (nt, nw, 3) N
    moment_y: np.ndarray          # (nt, nw) about each wing's root leading edge
    U: np.ndarray                 # (nt,)
    wake: list = field(default_factory=list)
    surface: list = field(default_factory=list)


class UVLM:
    """Unsteady vortex lattice for several wings; wake rows are stored newest first."""

    def __init__(self, n_wings, nc, ns, chord, rho, n_wake, mirror=False, wake=None):
        self.nw, self.nc, self.ns, self.chord = n_wings, nc, ns, chord
        self.rho, self.n_wake, self.mirror = rho, n_wake, mirror
        self.opt = wake or WakeOptions()
        self.nodes = [None] * n_wings           # wake nodes (rows+1, ns+1, 3), row 0 = TE
        self.gw = [np.zeros((0, ns))] * n_wings
        self.age = np.zeros(0)
        self.G = None

    def _segments(self):
        A, B, G, T = [], [], [], []
        for R, g in zip(self.nodes, self.gw):
            a, b, s = lattice_segments(R, g)
            age = np.append(0.0, self.age)    # line 0 lies on the trailing edge
            A.append(a); B.append(b); G.append(s)
            T.append(np.concatenate([np.repeat(age, self.ns),
                                     np.repeat(self.age, self.ns + 1)]))
        A, B, G, T = map(np.concatenate, (A, B, G, T))
        o = self.opt
        rc = o.core0 * self.chord + np.sqrt(4 * LAMB * (o.nu + o.squire * np.abs(G)) * T)
        return A, B, G, rc ** 2                 # Eq. (10), with nu*delta_v expanded

    def step(self, X, Xdot, Uinf, dt):
        """X, Xdot: aerodynamic node positions/velocities per wing; Uinf: (3,).

        Returns per wing (lattice, steady pressure, unsteady pressure), positive along
        the panel normal, and convects the wake to the next instant.
        """
        lats = [build_lattice(x) for x in X]
        for k, l in enumerate(lats):
            if self.nodes[k] is None:
                self.nodes[k] = l.rings[-1:].copy()
            else:                               # row 0 follows the trailing edge
                self.nodes[k] = np.concatenate([l.rings[-1:], self.nodes[k]])
        P = np.concatenate([l.colloc.reshape(-1, 3) for l in lats])
        N = np.concatenate([l.normal.reshape(-1, 3) for l in lats])
        infl = ring_influence(P, np.concatenate([ring_corners(l.rings) for l in lats]),
                              self.mirror)
        Vb = np.concatenate([.25 * (v[1:, 1:] + v[:-1, :-1] + v[:-1, 1:] + v[1:, :-1])
                             .reshape(-1, 3) for v in map(_ring_velocity, Xdot)])
        V = Uinf - Vb
        has_wake = len(self.age) > 0
        if has_wake:
            seg = self._segments()
            # Kutta condition: wake line 0 coincides with the bound trailing-edge vortex and
            # must cancel it exactly on the wing, so it may not be smoothed there.
            rc2 = seg[3].copy()
            per_wing = len(rc2) // self.nw
            for k in range(self.nw):
                rc2[k * per_wing:k * per_wing + self.ns] = 0.0
            V = V + segments_velocity(P, *seg[:3], rc2, self.mirror)
        A = np.einsum("prk,pk->pr", infl, N)
        G = lu_solve(lu_factor(A), -np.einsum("pk,pk->p", V, N))
        V = V + np.einsum("prk,r->pk", infl, G)
        dG = np.zeros_like(G) if self.G is None else (G - self.G) / dt
        self.G = G
        shp = (self.nw, self.nc, self.ns)
        Gw, Vw, dGw = G.reshape(shp), V.reshape(shp + (3,)), dG.reshape(shp)
        out = [(l, steady_pressure(l, Gw[k], Vw[k], self.rho), self.rho * dGw[k])
               for k, l in enumerate(lats)]

        # convect (Eq. 9): every wake node, including those now on the trailing edge
        Q = np.concatenate([w.reshape(-1, 3) for w in self.nodes])
        vel = np.broadcast_to(np.asarray(Uinf, float), Q.shape).copy()
        if self.opt.free:
            a, b, g = map(np.concatenate, zip(*[lattice_segments(l.rings, Gw[k])
                                                for k, l in enumerate(lats)]))
            rc2 = np.full(len(g), (self.opt.core0 * self.chord) ** 2)
            if has_wake:
                a, b, g, rc2 = (np.concatenate([u, w]) for u, w in zip((a, b, g, rc2), seg))
            vel += segments_velocity(Q, a, b, g, rc2, self.mirror)
        Q += vel * dt
        keep = min(len(self.age) + 1, self.n_wake)
        Q = Q.reshape(self.nw, -1, self.ns + 1, 3)
        for k in range(self.nw):
            self.nodes[k] = Q[k, :keep].copy()
            self.gw[k] = np.concatenate([Gw[k, -1:], self.gw[k]])[:keep]
        self.age = np.concatenate([[0.0], self.age])[:keep] + dt
        return out


def _ring_velocity(v):
    r = v.copy()
    r[:-1] += .25 * (v[1:] - v[:-1]); r[-1] += .25 * (v[-1] - v[-2])
    return r


def simulate(model, U, t_end, tip0, wake=None, snapshots=(), extrapolate=False):
    """Aeroelastic response.

    U        speed, or function of time (the step follows dt = c/(Nc U))
    tip0     initial trailing-edge tip displacement of each wing, m, imposed in mode 1
    extrapolate  use 1.5 f(n) - 0.5 f(n-1) as the held load; removes the half-step lag
    """
    m = model
    speed = U if callable(U) else (lambda t: U)
    nw, nm = len(m.placements), len(m.modes.omega)
    tip_phi = m.modes.phi.reshape(m.modes.shape + (nm,))[-1, -1]
    q = np.zeros((nw, nm)); qd = np.zeros((nw, nm))
    q[:, 0] = np.broadcast_to(tip0, nw) / tip_phi[0]
    X0 = [p.to_3d(m.aero_grid) for p in m.placements]
    aero = UVLM(nw, m.nc, m.ns, m.chord, m.rho, m.n_wake, m.mirror, wake)
    shape = (m.nc + 1, m.ns + 1)
    c = 2 * m.zeta * m.modes.omega
    t, f_old, props = 0.0, None, {}
    rec, res_w, res_s = [], [], []
    pend = sorted(snapshots)
    while t < t_end:
        u = speed(t); dt = m.dt(u)
        disp = lambda a: [(m.transfer.aero @ a[k]).reshape(shape)[..., None] * p.normal
                          for k, p in enumerate(m.placements)]
        X = [x + d for x, d in zip(X0, disp(q))]
        out = aero.step(X, disp(qd), np.array([u, 0., 0.]), dt)
        f, F, My = np.zeros((nw, nm)), np.zeros((nw, 3)), np.zeros(nw)
        for k, (lat, ps, pu) in enumerate(out):
            n0 = m.placements[k].normal
            cosn = lat.normal @ n0                       # modal motion is along n0
            fs = m.pg_factor * ps * lat.area; fu = m.pg_factor * pu * lat.area
            f[k] = (m.transfer.steady.T @ (fs * cosn).ravel()
                    + m.transfer.unsteady.T @ (fu * cosn).ravel())
            F[k], My[k] = panel_resultants(lat, fs, fu, X0[k][0, 0])
        rec.append((t, q.copy(), q @ tip_phi, F, My, u))
        if pend and t >= pend[0]:
            pend.pop(0)
            res_w.append([w.copy() for w in aero.nodes]); res_s.append(X)
        if dt not in props:
            props[dt] = zoh(m.modes.omega, c, dt)
        Ad, Bd = props[dt]
        fh = 1.5 * f - .5 * f_old if (extrapolate and f_old is not None) else f
        f_old = f
        s = Ad @ np.concatenate([q, qd], axis=1).T + Bd @ fh.T
        q, qd = s[:nm].T.copy(), s[nm:].T.copy()
        t += dt
        if not np.all(np.isfinite(q)) or np.abs(q @ tip_phi).max() > m.planform.span:
            break                                        # diverged beyond any validity
    return Result(*(np.array(a) for a in zip(*rec)), res_w, res_s)


def panel_resultants(lat, fs, fu, ref):
    """Total force, and y-moment about ref (positive nose up with x aft, z up)."""
    R = lat.rings
    ps = .5 * (R[:-1, 1:] + R[:-1, :-1])                 # bound-vortex midpoints
    Fs, Fu = fs[..., None] * lat.normal, fu[..., None] * lat.normal
    M = np.cross(ps - ref, Fs) + np.cross(lat.colloc - ref, Fu)
    return (Fs + Fu).sum((0, 1)), M[..., 1].sum()


def prescribed(grid2d, placements, motion, U, t_end, rho=1.0, mirror=False, wake=None,
               wake_chords=10.0):
    """Rigid prescribed motion. motion(t, k) -> (h, hdot, alpha, alphadot, x_axis).

    h: plunge (up), alpha: nose-up pitch about x_axis (from the root leading edge).
    Returns t, CL, CM (nose up, about x_axis) of shape (nt, nw).
    """
    nc, ns = grid2d.shape[0] - 1, grid2d.shape[1] - 1
    chord = grid2d[-1, 0, 0] - grid2d[0, 0, 0]
    dt = chord / (nc * U)
    aero = UVLM(len(placements), nc, ns, chord, rho, int(round(wake_chords * nc)), mirror, wake)
    X0 = [p.to_3d(grid2d) for p in placements]
    T, CL, CM = [], [], []
    for n in range(int(round(t_end / dt)) + 1):
        t = n * dt
        X, Xd, axes = [], [], []
        for k, x in enumerate(X0):
            h, hd, a, ad, xa = motion(t, k)
            o = x[0, 0] + np.array([xa, 0, 0])
            r = x - o
            c, s = np.cos(a), np.sin(a)
            rot = np.stack([c * r[..., 0] + s * r[..., 2], r[..., 1],
                            -s * r[..., 0] + c * r[..., 2]], axis=-1)
            X.append(o + rot + np.array([0, 0, h]))
            Xd.append(np.stack([ad * rot[..., 2], 0 * rot[..., 0], hd - ad * rot[..., 0]], -1))
            axes.append(o + np.array([0, 0, h]))
        out = aero.step(X, Xd, np.array([U, 0., 0.]), dt)
        S = sum(out[0][0].area.ravel()); qS = .5 * rho * U * U * S
        FM = [panel_resultants(l, ps * l.area, pu * l.area, axes[k])
              for k, (l, ps, pu) in enumerate(out)]
        T.append(t); CL.append([f[2] / qS for f, _ in FM]); CM.append([m / (qS * chord) for _, m in FM])
    return np.array(T), np.array(CL), np.array(CM)
