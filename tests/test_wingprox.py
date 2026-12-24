import numpy as np
import pytest
from wingprox.geometry import Planform, biplane, single
from wingprox.linear import FlutterSolver
from wingprox.model import CHORD, paper_wing
from wingprox.reference import theodorsen_loads
from wingprox.timedomain import WakeOptions, prescribed, simulate
from wingprox.uvlm import ring_corners, ring_influence, segments_velocity, lattice_segments


@pytest.mark.parametrize("sweep, hz", [
    (0, (1.489, 7.785, 9.294, 24.789, 26.142, 45.865)),
    (20, (1.351, 7.240, 9.019, 21.217, 26.994, 39.647)),
    (45, (0.820, 4.801, 8.134, 13.198, 24.699, 25.120))])
def test_table3_frequencies(sweep, hz):
    assert paper_wing(sweep_deg=sweep).modes.freq_hz == pytest.approx(hz, rel=0.011)


def test_modes_mass_normalised_and_total_mass():
    m = paper_wing().modes
    assert m.mass == pytest.approx(2700 * .002 * .425 * 1.0625)
    f = m.phi[:, 0] ** 2                      # translational inertia dominates mode 1
    w = np.ones(m.shape); w[[0, -1]] *= .5; w[:, [0, -1]] *= .5
    assert (f * w.ravel()).sum() * m.mass / (20 * 35) == pytest.approx(1, rel=5e-3)


def test_net_segments_equal_rings():
    rng = np.random.default_rng(0)
    R = np.dstack([*np.meshgrid(np.arange(4.), np.arange(5.), indexing="ij"), rng.random((4, 5))])
    G, P = rng.random((3, 4)), rng.random((6, 3)) + [1, 1, 2]
    A, B, g = lattice_segments(R, G)
    for mirror in (False, True):
        ref = np.einsum("prk,r->pk", ring_influence(P, ring_corners(R), mirror), G.ravel())
        np.testing.assert_allclose(segments_velocity(P, A, B, g, 0 * g, mirror), ref, atol=1e-12)


@pytest.mark.parametrize("AR, cl", [(4, .322), (8, .403), (20, .466)])
def test_fig5_lift(AR, cl):
    got = prescribed(Planform(1, 1, AR).grid(8, 25), single(),
                     lambda t, k: (0, 0, np.radians(5), 0, 0), 1, 9, wake=WakeOptions(free=False))[1]
    assert got[-1, 0] == pytest.approx(cl, rel=.01)


@pytest.mark.parametrize("h, a", [(.04, 0), (0, .087)])
def test_converges_to_theodorsen(h, a):
    w = 1.0
    L, M = theodorsen_loads(.5, -.6, 2 * h, a)

    def errors(nc):
        t, cl, cm = prescribed(
            Planform(1, 1, 200).grid(nc, 4), single(),
            lambda t, k: (h * np.sin(w * t), h * w * np.cos(w * t), a * np.sin(w * t),
                          a * w * np.cos(w * t), .2),
            1, 15, wake=WakeOptions(free=False))
        i = t > 15 - 2 * np.pi
        return [np.abs(y[i, 0] - np.imag(z * np.exp(1j * w * t[i]))).max() / abs(z)
                for y, z in ((cl, L), (cm, M))]
    coarse, fine = errors(8), errors(32)
    assert fine[0] < .05
    assert fine[0] < .6 * coarse[0] and fine[1] < .5 * coarse[1]


def test_flutter_trends():
    f = lambda **k: FlutterSolver(paper_wing(**k)).flutter()
    base = f()
    assert base[0] == pytest.approx(25.6, rel=.05) and base[1].freq_hz == pytest.approx(5, rel=.08)
    near = f(placements=biplane(.2 * CHORD))
    assert near[0] == pytest.approx(17.2, rel=.07)
    v = near[2]; assert np.abs(v[:6] + v[6:]).max() < 1e-3 * np.abs(v).max()     # out of phase
    far = f(placements=biplane(100 * CHORD)); assert far[0] == pytest.approx(base[0], rel=2e-3)
    fwd, aft = (f(placements=biplane(.5 * CHORD, s * CHORD))[0] for s in (.5, -.5))
    assert fwd == pytest.approx(aft, rel=1e-6)


def test_time_domain_matches_linear_loose_solver():
    """Growth rate and frequency of the marched solution against the eigenvalue solver."""
    m = paper_wing()
    U, root, _ = FlutterSolver(m, "loose").flutter()
    r = simulate(m, U, 2.0, 1e-4, WakeOptions(free=False))
    x = r.tip[:, 0]; i = r.t > 1.0
    peak = lambda a, b: np.ptp(x[(r.t > a) & (r.t < b)])
    assert abs(np.log(peak(1.5, 2) / peak(1, 1.5)) / .5) < .15                   # 1/s, neutral
    up = np.nonzero((x[i][:-1] < 0) & (x[i][1:] >= 0))[0]
    f = (len(up) - 1) / np.ptp(r.t[i][up])
    assert f == pytest.approx(root.freq_hz, rel=.03)
