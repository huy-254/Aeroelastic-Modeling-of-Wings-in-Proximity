"""Figs. 4, 5, 6: prescribed-motion UVLM against Theodorsen and the paper. About a minute."""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from paper_data import FIG5
from wingprox.geometry import Planform, biplane, single
from wingprox.reference import theodorsen_loads
from wingprox.timedomain import WakeOptions, prescribed

A5, K, AXIS = np.radians(5), .5, .2
W = K / .5                                           # chord 1, U 1
FLAT = WakeOptions(free=False)


def harmonic(h, alpha, phase=(0., 0.)):
    def motion(t, k):
        s, c = np.sin(W * t + phase[k]), np.cos(W * t + phase[k])
        return h * s, h * W * c, alpha * s, alpha * W * c, AXIS
    return motion


def main():
    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    print("Fig. 5: CL at U t/c = 9 (paper)")
    for AR, c in zip(FIG5, ("#2a6fbb", "#c8553d", "#3a8f5c", "#7d5ba6")):
        t, cl, _ = prescribed(Planform(1, 1, AR).grid(8, 25), single(),
                              lambda t, k: (0, 0, A5, 0, 0.), 1., 9., wake=FLAT)
        print(f"  AR {AR:2d}: {cl[-1, 0]:.3f} ({FIG5[AR]})")
        ax[0, 0].plot(t[1:], cl[1:, 0], color=c, label=f"AR = {AR}")
        ax[0, 0].plot(9, FIG5[AR], "o", mfc="none", color=c)
    ax[0, 0].set(xlabel="U t/c", ylabel="CL", ylim=(.25, .5), title="Fig. 5: sudden start, 5 deg (circles: paper)")

    high = Planform(1, 1, 200).grid(16, 6)
    T = 2 * np.pi / W
    t, cl, cm = prescribed(high, single(), harmonic(.04, A5), 1., 1.5 * T, wake=FLAT)
    L, M = theodorsen_loads(K, -.6, .08, A5)
    ref = lambda z: np.imag(z * np.exp(1j * W * t))
    last = t > .5 * T
    aeff = np.degrees(A5 * np.sin(W * t) - .04 * W * np.cos(W * t))
    for a, y, z, n in ((ax[0, 1], cl, L, "CL"), (ax[1, 0], cm, M, "CM")):
        e = np.abs(y[last, 0] - ref(z)[last]).max() / abs(z)
        print(f"Fig. 4: {n}: largest difference from Theodorsen {100 * e:.1f}% of the amplitude")
        a.plot(aeff[last], ref(z)[last], "k:", label="Theodorsen")
        a.plot(aeff[last][::4], y[last, 0][::4], "o", mfc="none", color="#2a6fbb", label="UVLM")
        a.set(xlabel="effective angle [deg]", ylabel=n, title=f"Fig. 4: {n}, k = 0.5")

    g = Planform(1, 1, 200).grid(8, 6)
    t, c1, _ = prescribed(g, single(), harmonic(0, A5), 1., 1.5 * T, wake=FLAT)
    _, ci, _ = prescribed(g, biplane(.5), harmonic(0, A5), 1., 1.5 * T, wake=FLAT)
    _, co, _ = prescribed(g, biplane(.5), harmonic(0, A5, (0, np.pi)), 1., 1.5 * T, wake=FLAT)
    last = t > .5 * T
    print("Fig. 6: CL amplitude, lower wing: single %.2f (0.43), in-phase %.2f (0.32), "
          "out-of-phase %.2f (0.70)" % tuple(np.ptp(x[last, 0]) / 2 for x in (c1, ci, co)))
    for x, n, c in ((c1, "single", "k"), (ci, "in phase, lower", "#2a6fbb"), (co, "out of phase, lower", "#c8553d")):
        ax[1, 1].plot(t[last] / T, x[last, 0], color=c, label=n)
    ax[1, 1].set(xlabel="t / period", ylabel="CL", title="Fig. 6: pitching wings, gap 0.5c")
    for a in ax.flat:
        a.legend(frameon=False, fontsize=8); a.grid(alpha=.25)
    fig.tight_layout()
    (ROOT / "results").mkdir(exist_ok=True)
    fig.savefig(ROOT / "results" / "aero_validation.png", dpi=150)


if __name__ == "__main__":
    main()
