"""Free-wake aeroelastic responses (Figs. 14, 15, 18, 20, 22, 25, 27) for any configuration.

Examples
  python scripts/time_response.py --speed 27.35 --tip0 5
  python scripts/time_response.py --speed 25 --gap 0.8 --tip0 -5 5 --name biplane_out
  python scripts/time_response.py --speed 25 --gap 0.5 --stagger 0.5 --tip0 -5 5
"""
import argparse, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from wingprox.geometry import biplane, single
from wingprox.model import CHORD, paper_wing
from wingprox.timedomain import WakeOptions, simulate


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--speed", type=float, required=True, help="m/s")
    a.add_argument("--time", type=float, default=2.0, help="s")
    a.add_argument("--gap", type=float, help="d/c; omit for a single wing")
    a.add_argument("--stagger", type=float, default=0.0, help="s_t/c")
    a.add_argument("--sweep", type=float, default=0.0, help="deg")
    a.add_argument("--dihedral", type=float, default=0.0, help="deg")
    a.add_argument("--aspect-ratio", type=float, default=2.5)
    a.add_argument("--rho", type=float, default=1.225)
    a.add_argument("--damping", type=float, default=0.0, help="structural modal damping ratio")
    a.add_argument("--tip0", type=float, nargs="+", default=[5.0], help="initial tip displacement per wing, mm")
    a.add_argument("--flat-wake", action="store_true")
    a.add_argument("--name", default="response")
    o = a.parse_args()
    place = (single(o.dihedral) if o.gap is None else
             biplane(o.gap * CHORD, o.stagger * CHORD, o.dihedral))
    m = paper_wing(o.aspect_ratio, o.sweep, place, rho=o.rho, zeta=o.damping)
    r = simulate(m, o.speed, o.time, np.array(o.tip0) / 1e3, WakeOptions(free=not o.flat_wake),
                 snapshots=[o.time - 2 * m.dt(o.speed)])
    out = ROOT / "results"; out.mkdir(exist_ok=True)
    names = ["wing"] if o.gap is None else ["lower", "upper"]
    np.savetxt(out / f"{o.name}.csv", np.column_stack([r.t, r.tip * 1e3]), delimiter=",", fmt="%.6g",
               header="t_s," + ",".join(f"{n}_tip_mm" for n in names), comments="")
    fig = plt.figure(figsize=(12, 4.2))
    ax, ax3 = fig.add_subplot(121), fig.add_subplot(122, projection="3d")
    for k, (n, c) in enumerate(zip(names, ("#2a6fbb", "#c8553d"))):
        ax.plot(r.t, r.tip[:, k] * 1e3, color=c, lw=1.3, label=n)
        if r.wake:
            w, s = r.wake[-1][k], r.surface[-1][k]
            ax3.plot_wireframe(*np.moveaxis(w, -1, 0), color=c, lw=.3)
            ax3.plot_surface(*np.moveaxis(s, -1, 0), color="0.3")
        last = r.t > r.t[-1] / 2
        x = r.tip[last, k] - r.tip[last, k].mean()
        up = np.nonzero((x[:-1] < 0) & (x[1:] >= 0))[0]
        f = (len(up) - 1) / (r.t[last][up[-1]] - r.t[last][up[0]]) if len(up) > 1 else np.nan
        half = len(x) // 2
        print(f"{n}: amplitude {np.ptp(x[:half]) * 500:.3f} -> {np.ptp(x[half:]) * 500:.3f} mm "
              f"(3rd -> 4th quarter), {f:.2f} Hz")
    ax.set(xlabel="time [s]", ylabel="tip displacement [mm]", title=f"U = {o.speed} m/s")
    ax.legend(frameon=False); ax.grid(alpha=.25)
    ax3.set_box_aspect((4, 1.5, 1)); ax3.set(xlabel="x", ylabel="y", title="wake")
    fig.tight_layout(); fig.savefig(out / f"{o.name}.png", dpi=150)


if __name__ == "__main__":
    main()
