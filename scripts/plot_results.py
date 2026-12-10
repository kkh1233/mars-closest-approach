"""Draw every figure in results/ from the CSV files written by the C++ programs.
Usage (from the project root): python scripts/plot_results.py
"""
import csv
import math
import pathlib
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
CSV, OUT = ROOT / "results" / "csv", ROOT / "results"
AU_KM = 149597870.700

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8,
                     "figure.dpi": 150, "savefig.bbox": "tight"})
# categorical palette (fixed order), validated for colour-vision deficiency
COL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#7d4cd8"]
METHOD_COL = {"Euler": COL[1], "RK2": COL[3], "RK4": COL[0], "Verlet": COL[2], "Exact": "#333333"}
INK = "#333333"


def rows(name):
    with open(CSV / name, newline="") as f:
        return list(csv.DictReader(f))


def save(fig, name):
    fig.savefig(OUT / name)
    plt.close(fig)
    print("saved", name)


# ---------------- Q1 ----------------
def q1_orbit_fit():
    pts = rows("q1_points.csv")
    base = {r["solver"]: r for r in rows("q1_base.csv")}["NormalEquation"]
    a, e = float(base["a_au"]), float(base["e"])
    x = [float(p["x_au"]) for p in pts]
    y = [float(p["y_au"]) for p in pts]
    # rebuild the fitted ellipse from its conic: centre from the stored focus offset is not enough, so refit points
    fig, ax = plt.subplots(figsize=(5.2, 5))
    ax.plot(x[::4], y[::4], "o", ms=3, color=COL[0], label="JPL positions (every 4th day)")
    # ellipse with focus at the origin, oriented by the perihelion point (closest data point)
    i_min = min(range(len(x)), key=lambda i: x[i] ** 2 + y[i] ** 2)
    ang = math.atan2(y[i_min], x[i_min])
    th = [2 * math.pi * k / 400 for k in range(401)]
    r = [a * (1 - e * e) / (1 + e * math.cos(t)) for t in th]
    ax.plot([ri * math.cos(t + ang) for ri, t in zip(r, th)], [ri * math.sin(t + ang) for ri, t in zip(r, th)],
            "-", color=COL[1], lw=1.6, label=f"LSM ellipse  a = {a:.6f} AU, e = {e:.5f}")
    ax.plot(0, 0, "*", ms=14, color=COL[3], label="Sun (focus)")
    ax.set_aspect("equal")
    ax.set_xlabel("x in orbit plane [AU]")
    ax.set_ylabel("y in orbit plane [AU]")
    ax.set_title("Q1. Mars orbit recovered by least squares (one Mars year)", color=INK)
    ax.legend(loc="lower left", fontsize=8, frameon=False)
    save(fig, "q1_orbit_fit.png")


def q1_coverage_noise():
    cov = [r for r in rows("q1_coverage.csv") if r["solver"] == "NormalEquation"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    c = [float(r["coverage"]) * 100 for r in cov]
    a1.semilogy(c, [abs(float(r["a_rel_err"])) for r in cov], "-o", color=COL[0], ms=4, label="|a error| / a")
    a1.semilogy(c, [abs(float(r["e_abs_err"])) / 0.0934 for r in cov], "-s", color=COL[1], ms=4, label="|e error| / e")
    a1.axvline(100, color="#999", ls=":", lw=1)
    a1.set_xlabel("observed part of the orbit [%]")
    a1.set_ylabel("relative error vs NASA J2000")
    a1.set_title("(a) How much of the orbit is needed", color=INK)
    a1.legend(frameon=False, fontsize=8)

    noise = rows("q1_noise.csv")
    for k, frac in enumerate(["0.25", "1"]):
        by = defaultdict(list)
        for r in noise:
            if r["coverage"] == frac:
                by[float(r["sigma_au"])].append(abs(float(r["a_rel_err"])))
        s = sorted(by)
        mean = [sum(by[v]) / len(by[v]) for v in s]
        a2.loglog([v * AU_KM for v in s], mean, "-o", ms=4, color=COL[k],
                  label=f"{float(frac) * 100:.0f}% of orbit observed")
    a2.set_xlabel("noise added to each coordinate, 1 sigma [km]")
    a2.set_ylabel("mean |a error| / a (30 trials)")
    a2.set_title("(b) Measurement noise", color=INK)
    a2.legend(frameon=False, fontsize=8)
    fig.suptitle("Q1. Parameters that limit the LSM orbit fit", color=INK)
    save(fig, "q1_coverage_noise.png")


# ---------------- Q2 ----------------
def q2_kepler():
    pl = rows("q2_kepler3.csv")
    sm = {r["quantity"]: r for r in rows("q2_summary.csv")}
    k = float(sm["exponent_k"]["value"])
    x = [float(r["log10_a_au"]) for r in pl]
    y = [float(r["log10_T_day"]) for r in pl]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(5.5, 5.5), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    a1.plot(x, y, "o", color=COL[0], ms=6, label="NASA fact sheet (8 planets)")
    a1.plot(x, [float(r["fit_log10_T"]) for r in pl], "-", color=COL[1], label=f"LSM line, slope k = {k:.4f}")
    for r, xi, yi in zip(pl, x, y):
        a1.annotate(r["planet"], (xi, yi), xytext=(4, -10), textcoords="offset points", fontsize=8, color=INK)
    a1.set_ylabel("log10 T [day]")
    a1.set_title("Q2. Kepler's third law: theory k = 1.5", color=INK)
    a1.legend(frameon=False, fontsize=8)
    a2.axhline(0, color="#999", lw=1)
    a2.plot(x, [float(r["residual"]) * 1e3 for r in pl], "o", color=COL[0], ms=5)
    a2.set_xlabel("log10 a [AU]")
    a2.set_ylabel("residual [x1e-3]")
    save(fig, "q2_kepler3.png")


# ---------------- Q3 ----------------
def q3_error_vs_dt():
    data = rows("q3_convergence.csv")
    orders = {(r["type"], r["method"]): float(r["measured_order"]) for r in rows("q3_orders.csv")}
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for m in ["Euler", "RK2", "Verlet", "RK4"]:
        for typ, ls in (("double", "-"), ("float", "--")):
            d = [r for r in data if r["method"] == m and r["type"] == typ]
            lab = f"{m} ({typ}, slope {orders[(typ, m)]:.2f})" if typ == "double" else f"{m} (float)"
            ax.loglog([float(r["dt_day"]) for r in d], [float(r["final_err_au"]) for r in d], ls, marker="o",
                      ms=3, color=METHOD_COL[m], lw=1.5 if typ == "double" else 1, label=lab,
                      alpha=1 if typ == "double" else 0.7)
    ax.set_xlabel("time step dt [day]")
    t_total = float(data[0]["dt_day"]) * float(data[0]["steps"])           # same run length for every row
    ax.set_ylabel(f"position error after {t_total:g} days [AU]")
    ax.set_title("Q3. Error vs dt (exact Kepler solution as reference)", color=INK)
    ax.legend(fontsize=7, frameon=False, ncol=2, loc="lower right")
    save(fig, "q3_error_vs_dt.png")


def q3_snr_vs_time():
    data = [r for r in rows("q3_convergence.csv") if r["type"] == "double"]
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    for m in ["Euler", "RK2", "Verlet", "RK4"]:
        d = [r for r in data if r["method"] == m]
        ax.semilogx([float(r["time_s"]) for r in d], [float(r["snr_db"]) for r in d], "-o", ms=3,
                    color=METHOD_COL[m], label=m)
    ax.axhline(100, color="#999", ls=":", lw=1)
    ax.text(1.2e-6, 103, "SNR = 100 dB", fontsize=8, color=INK)
    ax.set_xlabel("computation time per run (Release, median of 5) [s]")
    ax.set_ylabel("accuracy SNR [dB]")
    ax.set_title("Q3. Performance = accuracy / time (lecture 3, Drill 2)", color=INK)
    ax.legend(frameon=False, fontsize=8)
    save(fig, "q3_snr_vs_time.png")


def q3_conservation():
    data = rows("q3_conservation.csv")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for m in ["Euler", "RK2", "Verlet", "RK4"]:
        d = [r for r in data if r["method"] == m]
        t = [float(r["t_day"]) / 365.25 for r in d]
        a1.semilogy(t, [max(abs(float(r["dE_rel"])), 1e-16) for r in d], color=METHOD_COL[m], lw=1, label=m)
        a2.semilogy(t, [max(abs(float(r["dh_rel"])), 1e-16) for r in d], color=METHOD_COL[m], lw=1, label=m)
    a1.set_ylabel("|energy error| / |E0|")
    a2.set_ylabel("|angular momentum error| / h0")
    for a in (a1, a2):
        a.set_xlabel("time [year]")
        a.legend(frameon=False, fontsize=8)
    a1.set_title("(a) Energy, dt = 4 day, 50 orbits", color=INK)
    a2.set_title("(b) Angular momentum", color=INK)
    fig.suptitle("Q3. Conservation: Euler drifts, Verlet stays bounded", color=INK)
    save(fig, "q3_conservation.png")


def q3_orbits():
    data = rows("q3_traj.csv")
    fig, ax = plt.subplots(figsize=(5.2, 5))
    for m in ["Exact", "Euler", "RK2", "Verlet", "RK4"]:
        d = [r for r in data if r["method"] == m]
        ax.plot([float(r["x_au"]) for r in d], [float(r["y_au"]) for r in d], lw=0.8 if m != "Exact" else 2,
                color=METHOD_COL[m], label=m, ls="--" if m == "Exact" else "-")
    ax.plot(0, 0, "*", ms=12, color=COL[3])
    ax.set_aspect("equal")
    ax.set_xlabel("x [AU]")
    ax.set_ylabel("y [AU]")
    t = sorted({float(r["t_day"]) for r in data})
    ax.set_title(f"Q3. 10 Mars orbits with dt = {t[1] - t[0]:g} day", color=INK)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    save(fig, "q3_orbits_dt8.png")


# ---------------- Q4 ----------------
LABELS = {"2body_helio": "2-body (Sun + Mars, heliocentric)", "lsm_only": "LSM only (fitted ellipse, no integration)",
          "nbody_Sun+Mars": "n-body: Sun + Mars (barycentric)", "nbody_+Jupiter": "n-body: + Jupiter",
          "nbody_+Saturn": "n-body: + Saturn", "nbody_all_planets": "n-body: all 8 planets"}


def q4_error_vs_time():
    data = rows("q4_error_vs_time.csv")
    fig, ax = plt.subplots(figsize=(7, 4.4))
    for i, m in enumerate(LABELS):
        d = [r for r in data if r["model"] == m and float(r["day"]) > 0]
        ax.semilogy([float(r["day"]) / 365.25 for r in d], [max(float(r["err_km"]), 1) for r in d], color=COL[i],
                    lw=1.4, label=LABELS[m])
    ax.set_xlabel("prediction time after 2016-01-01 [year]")
    ax.set_ylabel("distance from JPL position [km]")
    ax.set_title("Q4. Predicting Mars: which missing force causes the error?", color=INK)
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    save(fig, "q4_error_vs_time.png")


def q4_dt():
    data = rows("q4_dt.csv")
    fig, ax = plt.subplots(figsize=(5.6, 4))
    for m in ["RK4", "Verlet"]:
        d = [r for r in data if r["method"] == m]
        ax.loglog([float(r["dt_day"]) for r in d], [float(r["err_10y_km"]) for r in d], "-o", ms=4,
                  color=METHOD_COL[m], label=m)
    ax.set_xlabel("time step dt [day]")
    ax.set_ylabel("Mars error after 10 years [km]")
    ax.set_title("Q4. All planets: RK4 hits a floor (~220 km) = model error", color=INK)
    ax.legend(frameon=False, fontsize=8)
    save(fig, "q4_error_vs_dt.png")


# ---------------- Mars planner ----------------
def planner_distance():
    from datetime import datetime, timedelta
    jd0 = 2457388.5
    to_year = lambda jd: 2016 + (jd - jd0) / 365.25
    track = rows("planner_track.csv")
    appr = rows("planner_approaches.csv")
    launch = rows("planner_launch.csv")
    with open(ROOT / "data" / "mars_geo_daily.csv", newline="") as f:
        geo = list(csv.DictReader(f))
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 5.6), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
    a1.plot([to_year(float(r["jd_tdb"])) for r in geo],
            [math.sqrt(sum(float(r[k]) ** 2 for k in ("x_au", "y_au", "z_au"))) * AU_KM / 1e6 for r in geo],
            color="#999999", lw=4, alpha=0.5, label="JPL Horizons")
    a1.plot([to_year(float(r["jd"])) for r in track], [float(r["dist_km"]) / 1e6 for r in track], color=COL[0],
            lw=1.2, label="simulation (Sun + 8 planets, RK4)")
    a1.plot([to_year(float(r["jd_sim"])) for r in appr], [float(r["dist_km_sim"]) / 1e6 for r in appr], "v",
            color=COL[1], ms=7, label="closest approach (found by central difference)")
    for k, r in enumerate(launch):
        a1.axvline(to_year(float(r["jd_launch"])), color=COL[2], ls=":", lw=1.2,
                   label="Hohmann launch window" if k == 0 else None)
    a1.set_ylim(30, 520)                      # room for the legend above the curve
    a1.set_ylabel("Earth-Mars distance [million km]")
    a1.set_title("Mars planner: closest approaches and launch windows 2016-2032", color=INK)
    a1.legend(frameon=False, fontsize=8, loc="upper left", ncol=2)
    a2.axhline(0, color="#999", lw=1)
    ok = [r for r in appr if r["time_err_hours"] != "nan"]
    a2.plot([to_year(float(r["jd_sim"])) for r in ok], [float(r["time_err_hours"]) for r in ok], "o-", color=COL[1],
            ms=5, label="time error [h]")
    a2.set_ylabel("time error [hour]")
    a2.set_xlabel("year")
    a2.set_ylim(-2, 2)
    save(fig, "planner_distance.png")


if __name__ == "__main__":
    q1_orbit_fit()
    q1_coverage_noise()
    q2_kepler()
    q3_error_vs_dt()
    q3_snr_vs_time()
    q3_conservation()
    q3_orbits()
    q4_error_vs_time()
    q4_dt()
    planner_distance()
