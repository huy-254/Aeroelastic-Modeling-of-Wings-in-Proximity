"""Tables 1 (AGARD) and 3, Figs. 12, 13, 16, 17, 21, 23, 24, 26: linear flutter solver.

Writes results/flutter_study.csv and results/flutter_study.png. Takes well under a minute.
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(v, "1")                # parallel over cases instead
import csv, sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np
import paper_data as ref
from wingprox import agard
from wingprox.geometry import biplane
from wingprox.linear import FlutterSolver
from wingprox.model import CHORD, paper_wing


def cases():
    """(figure, series, x, model options, paper speed, paper frequency)"""
    out = [("fig12a", "struct", f"{a}x{b}", dict(struct=(a, b)), u, None) for a, b, u in
           ((5, 14, 26.7), (10, 21, 26.0), (13, 25, 25.75), (16, 28, 25.62), (20, 35, 25.62), (25, 42, 25.63))]
    out += [("fig12b", "aero", f"{n}x12", dict(aero=(n, 12)), u, None) for n, u in
            ((4, 23.9), (5, 25.6), (6, 25.6), (8, 25.62), (10, 25.35), (12, 25.7), (14, 25.7))]
    out += [("fig13", "single", a, dict(aspect_ratio=a), *v) for a, v in ref.FIG13.items()]
    out += [("fig16", "single", s, dict(sweep_deg=s), *v) for s, v in ref.FIG16.items()]
    out += [("fig17", "sweep0", d, dict(placements=biplane(d * CHORD)), v, None) for d, v in ref.FIG17.items()]
    for s, tab in ref.FIG21.items():
        out += [("fig21", f"sweep{s}", d, dict(sweep_deg=s, placements=biplane(d * CHORD)), v, None)
                for d, v in tab.items()]
    out += [("fig23", "gap0.5", a, dict(placements=biplane(.5 * CHORD, 0, a)), v, None)
            for a, v in ref.FIG23.items()]
    for (d, s), tab in ref.FIG24_26.items():
        for st, v in tab.items():
            for sign in ((1,) if st == 0 else (-1, 1)):
                out.append(("fig24_26", f"gap{d}_sweep{s}", sign * st,
                            dict(sweep_deg=s, placements=biplane(d * CHORD, sign * st * CHORD)), *v))
    return out


def run(case):
    fig, series, x, opt, u, f = case
    r = FlutterSolver(paper_wing(**opt)).flutter()
    return fig, series, x, (r[0] if r else np.nan), (r[1].freq_hz if r else np.nan), u, f


def main():
    out = ROOT / "results"; out.mkdir(exist_ok=True)
    print("Table 3, modal frequencies [Hz] (paper in brackets)")
    for s, p in ref.TABLE3.items():
        f = paper_wing(sweep_deg=s).modes.freq_hz
        print(f"  {s:2d} deg", "  ".join(f"{a:.3f} ({b})" for a, b in zip(f, p)))
    m = agard.model()
    r = FlutterSolver(m).flutter()
    print(f"Table 1, AGARD 445.6: mass {m.modes.mass:.3f} kg (1.6989), U_f {r[0]:.1f} m/s, index "
          f"{agard.flutter_index(r[0]):.3f} (paper 0.448, experiment 0.446), "
          f"w_f/w_a {r[1].freq_hz / agard.F_ALPHA:.3f} (0.64, 0.535)")
    with ProcessPoolExecutor(mp_context=get_context("spawn")) as ex:
        rows = list(ex.map(run, cases()))
    with open(out / "flutter_study.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow("figure series x U_f f_f U_f_paper f_f_paper".split())
        for q in rows:
            w.writerow([*q[:3], f"{q[3]:.3f}", f"{q[4]:.3f}", q[5], "" if q[6] is None else q[6]])
    err = {}
    for q in rows:
        err.setdefault(q[0], []).append(100 * (q[3] / q[5] - 1))
    print("Flutter speed difference from the paper [%]: mean, min, max")
    for k, e in err.items():
        print(f"  {k:9s} {np.mean(e):+5.1f} {min(e):+5.1f} {max(e):+5.1f}   ({len(e)} points)")
    plot(rows, out / "flutter_study.png")


def plot(rows, path):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = ["#2a6fbb", "#c8553d", "#3a8f5c", "#7d5ba6"]
    panels = [("fig13", "Aspect ratio (Fig. 13)", 3, "U_f [m/s]"), ("fig16", "Sweep [deg] (Fig. 16)", 3, "U_f [m/s]"),
              ("fig17", "Gap d/c, unswept (Fig. 17)", 3, "U_f [m/s]"), ("fig21", "Gap d/c, swept (Fig. 21)", 3, "U_f [m/s]"),
              ("fig24_26", "Stagger s_t/c (Figs. 24, 26)", 3, "U_f [m/s]"),
              ("fig24_26", "Stagger s_t/c (Figs. 24, 26)", 4, "f_f [Hz]")]
    fig, axs = plt.subplots(2, 3, figsize=(14, 8))
    for ax, (key, xl, col, yl) in zip(axs.flat, panels):
        sel = [q for q in rows if q[0] == key]
        for c, s in zip(colors, dict.fromkeys(q[1] for q in sel)):
            d = np.array([(q[2], q[col], q[col + 2]) for q in sel if q[1] == s], float)
            d = d[d[:, 0].argsort()]
            ax.plot(d[:, 0], d[:, 1], color=c, lw=2, label=s)
            ax.plot(d[:, 0], d[:, 2], "o", mfc="none", color=c, ms=6)
        ax.set_xlabel(xl); ax.set_ylabel(yl); ax.grid(alpha=.25)
        ax.spines[["top", "right"]].set_visible(False)
        if len(dict.fromkeys(q[1] for q in sel)) > 1:
            ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Flutter boundary. Lines: this code (linearised UVLM). Circles: paper, read off the figures")
    fig.tight_layout(); fig.savefig(path, dpi=150)


if __name__ == "__main__":
    main()
