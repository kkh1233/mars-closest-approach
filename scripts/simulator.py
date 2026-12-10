"""Interactive orbit simulator.

Pick an integration method, a time step and which planets to include, press "Run".
The C++ engine (build/.../orbit_sim) integrates Mars for the chosen years and the window shows
  - Mars' path compared with the JPL path
  - the distance from the JPL position over time (km)
  - the relative energy error of the simulated system
The newest run is drawn step by step (Mars moves and the curves grow over time);
earlier runs stay on the plots (faded) so settings can be compared side by side.

Usage (project root, after building):
  python scripts/simulator.py
  python scripts/simulator.py --snapshot results/simulator_example.png   # one run, save the window, no GUI
"""
import argparse
import csv
import math
import pathlib
import subprocess

import matplotlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
METHODS = ["Euler", "RK2", "RK4", "Verlet"]
PLANETS = ["Jupiter", "Saturn", "EarthMoon", "Venus", "Mercury", "Uranus", "Neptune"]
COL = {"Euler": "#eb6834", "RK2": "#eda100", "RK4": "#2a78d6", "Verlet": "#1baf7a"}
MAX_HISTORY = 3                                         # earlier runs kept on screen
ANIM_FRAMES = 150                                       # frames used to draw one run
ANIM_INTERVAL_MS = 25                                   # time between frames (150 x 25 ms = about 4 s)


def find_engine():
    for p in ["build/Release/orbit_sim.exe", "build/orbit_sim.exe", "build/orbit_sim"]:
        if (ROOT / p).exists():
            return ROOT / p
    raise SystemExit("orbit_sim not found: build the project first (run_all.ps1 or cmake --build build --config Release)")


def run_engine(method, dt, years, planets):
    out = ROOT / "results" / "csv" / "sim_run.csv"
    cmd = [str(find_engine()), "--method", method, "--dt", repr(dt), "--years", str(years),
           "--bodies", ",".join(planets) if planets else "none", "--out", str(out)]
    res = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(res.stderr or res.stdout)
    with open(out, newline="") as f:
        rows = list(csv.DictReader(f))
    col = lambda k: [float(r[k]) for r in rows]
    return {"day": col("day"), "x": col("x_au"), "y": col("y_au"), "err": col("err_km"), "dE": col("dE_rel"),
            "log": res.stdout.strip()}


def load_truth():
    with open(ROOT / "data" / "mars_bary_daily.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    return [float(r["x_au"]) for r in rows], [float(r["y_au"]) for r in rows]


class Simulator:
    def __init__(self, plt):
        from matplotlib.widgets import Button, CheckButtons, RadioButtons, Slider
        self.plt = plt
        self.history = []
        self.fig = plt.figure(figsize=(13, 7.2))
        self.fig.canvas.manager.set_window_title("Mars orbit simulator")
        self.ax_orbit = self.fig.add_axes([0.04, 0.33, 0.40, 0.60])
        self.ax_err = self.fig.add_axes([0.52, 0.62, 0.45, 0.31])
        self.ax_en = self.fig.add_axes([0.52, 0.22, 0.45, 0.31])
        # controls
        self.radio = RadioButtons(self.fig.add_axes([0.04, 0.03, 0.09, 0.22]), METHODS, active=2)
        self.checks = CheckButtons(self.fig.add_axes([0.15, 0.03, 0.12, 0.22]), PLANETS, [True] * len(PLANETS))
        self.s_dt = Slider(self.fig.add_axes([0.36, 0.17, 0.2, 0.03]), "dt = 2^k day, k", -4, 0, valinit=-2, valstep=1)
        self.s_years = Slider(self.fig.add_axes([0.36, 0.11, 0.2, 0.03]), "years", 1, 10, valinit=10, valstep=1)
        self.b_run = Button(self.fig.add_axes([0.80, 0.03, 0.08, 0.06]), "Run")
        self.b_clear = Button(self.fig.add_axes([0.89, 0.03, 0.08, 0.06]), "Clear")
        self.b_run.on_clicked(lambda _: self.run())
        self.b_clear.on_clicked(lambda _: self.clear())
        self.info = self.fig.text(0.36, 0.03, "", fontsize=9, family="monospace")
        self.truth = load_truth()
        self.animate = True              # draw the newest run step by step
        self.timer = None
        self.anim = None

    def settings(self):
        method = self.radio.value_selected
        dt = 2.0 ** int(self.s_dt.val)
        years = int(self.s_years.val)
        planets = [p for p, on in zip(PLANETS, self.checks.get_status()) if on]
        return method, dt, years, planets

    def run(self):
        method, dt, years, planets = self.settings()
        try:
            r = run_engine(method, dt, years, planets)
        except RuntimeError as e:
            self.info.set_text(f"engine error: {e}")
            self.fig.canvas.draw_idle()
            return
        label = f"{method}, dt={dt:g} d, +{len(planets)} planets"
        self.history = (self.history + [(label, method, r)])[-MAX_HISTORY:]
        final = next((e for e in reversed(r["err"]) if not math.isnan(e)), float("nan"))
        self.info.set_text(f"{label}\n{r['log']}\nMars error after {years} y: {final:,.0f} km")
        self.draw(animate=self.animate)

    def clear(self):
        self.history = []
        self.info.set_text("")
        self.draw()

    @staticmethod
    def series(r):
        """time [year], error [km] and |energy error| ready for log axes (log axes cannot show 0)"""
        yrs = [d / 365.25 for d in r["day"]]
        err = [max(e, 1e-3) if not math.isnan(e) else float("nan") for e in r["err"]]
        en = [max(abs(v), 1e-17) for v in r["dE"]]
        return yrs, err, en

    def stop_animation(self):
        if self.timer is not None:
            self.timer.stop()
            self.timer = None

    def draw(self, animate=False):
        """Redraw everything. Earlier runs are drawn at once (faded);
        with animate=True the newest run is drawn step by step by a timer (see tick)."""
        self.stop_animation()
        ax_o, ax_e, ax_n = self.ax_orbit, self.ax_err, self.ax_en
        for ax in (ax_o, ax_e, ax_n):
            ax.clear()
            ax.grid(True, color="#e6e6e6")
        tx, ty = self.truth
        ax_o.plot(tx, ty, color="#999999", lw=3, alpha=0.5, label="JPL (truth)")
        ax_o.plot(0, 0, "*", color="#eda100", ms=12)
        n = len(self.history)
        self.anim = None
        for k, (label, method, r) in enumerate(self.history):
            latest = k == n - 1
            kw = dict(color=COL[method], lw=1.6 if latest else 0.9, alpha=1 if latest else 0.45,
                      ls="-" if latest else "--", label=label)
            yrs, err, en = self.series(r)
            if latest and animate:                     # empty lines, filled in by tick()
                lines = (ax_o.plot([], [], **kw)[0], ax_e.plot([], [], **kw)[0], ax_n.plot([], [], **kw)[0])
                dot = ax_o.plot([], [], "o", color=COL[method], ms=8)[0]
                self.anim = {"r": r, "yrs": yrs, "err": err, "en": en, "lines": lines, "dot": dot, "k": 0}
            else:
                ax_o.plot(r["x"], r["y"], **kw)
                ax_e.plot(yrs, err, **kw)
                ax_n.plot(yrs, en, **kw)

        # fixed axis ranges from all runs, so nothing jumps while the newest run is being drawn
        ax_o.set_aspect("equal")
        lim = max(1.8, max((max(map(abs, r["x"] + r["y"])) for _, _, r in self.history), default=1.8) * 1.05)
        ax_o.set_xlim(-lim, lim)
        ax_o.set_ylim(-lim, lim)
        ax_e.set_yscale("log")
        ax_n.set_yscale("log")
        if self.history:
            years = max(r["day"][-1] for _, _, r in self.history) / 365.25
            errs = [e for _, _, r in self.history for e in self.series(r)[1] if not math.isnan(e)]
            ens = [e for _, _, r in self.history for e in self.series(r)[2]]
            for ax, vals in ((ax_e, errs), (ax_n, ens)):
                ax.set_xlim(0, years)
                ax.set_ylim(min(vals) / 3, max(vals) * 3)
        ax_o.set_xlabel("x [AU] (barycentric)")
        ax_o.set_ylabel("y [AU]")
        ax_o.set_title("Mars path")
        ax_e.set_ylabel("distance from JPL [km]")
        ax_e.set_title("Position error")
        ax_n.set_xlabel("time since 2016-01-01 [year]")
        ax_n.set_ylabel("|energy error| / |E0|")
        ax_n.set_title("Energy conservation")
        if self.history:
            ax_o.legend(fontsize=7, loc="upper right", frameon=False)
            ax_e.legend(fontsize=7, loc="lower right", frameon=False)
        if self.anim is not None:
            self.timer = self.fig.canvas.new_timer(interval=ANIM_INTERVAL_MS)
            self.timer.add_callback(self.tick)
            self.timer.start()
        self.fig.canvas.draw_idle()

    def tick(self):
        """One animation frame: extend the newest run's path and curves, move the Mars dot."""
        a = self.anim
        if a is None:
            return
        total = len(a["yrs"])
        a["k"] = min(total, a["k"] + max(1, math.ceil(total / ANIM_FRAMES)))
        k, r = a["k"], a["r"]
        path, err_line, en_line = a["lines"]
        path.set_data(r["x"][:k], r["y"][:k])
        err_line.set_data(a["yrs"][:k], a["err"][:k])
        en_line.set_data(a["yrs"][:k], a["en"][:k])
        a["dot"].set_data([r["x"][k - 1]], [r["y"][k - 1]])
        self.ax_orbit.set_title(f"Mars path   t = {a['yrs'][k - 1]:4.1f} year")
        self.fig.canvas.draw_idle()
        if k >= total:
            self.stop_animation()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snapshot", help="save one run to this png instead of opening a window")
    args = ap.parse_args()
    if args.snapshot:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sim = Simulator(plt)
    if args.snapshot:
        sim.animate = False                      # a saved picture shows the finished runs
        # compare three settings, as a user would do by pressing Run three times
        for method, k in (("Euler", 0), ("Verlet", -2), ("RK4", -2)):
            sim.radio.set_active(METHODS.index(method))
            sim.s_dt.set_val(k)
            sim.run()
        sim.fig.savefig(ROOT / args.snapshot, dpi=110)
        print("saved", args.snapshot)
        # self-check: same setting as Q4 (all planets, RK4, dt 0.25 day) must stay near 220 km after 10 years,
        # and Euler with dt = 1 day must be far worse
        final = {m: next(e for e in reversed(r["err"]) if not math.isnan(e)) for _, m, r in sim.history}
        print("final error [km]:", {m: round(e) for m, e in final.items()})
        if not final["RK4"] < 1000 < final["Euler"]:
            raise SystemExit("simulator self-check FAILED")
    else:
        sim.draw()
        plt.show()


if __name__ == "__main__":
    main()
