"""Demo animation for the video: 10 Mars orbits with dt = 8 day.
Euler spirals outward, RK2 drifts slowly, RK4 and Verlet stay on the exact orbit.
Input : results/csv/q3_traj.csv   Output: results/demo_orbits.gif
"""
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

ROOT = pathlib.Path(__file__).resolve().parents[1]
COL = {"Exact": "#333333", "Euler": "#eb6834", "RK2": "#eda100", "Verlet": "#1baf7a", "RK4": "#2a78d6"}
EVERY = 3                                     # use every 3rd point -> about 290 frames

with open(ROOT / "results" / "csv" / "q3_traj.csv", newline="") as f:
    data = list(csv.DictReader(f))
traj = {m: ([float(r["x_au"]) for r in data if r["method"] == m][::EVERY],
            [float(r["y_au"]) for r in data if r["method"] == m][::EVERY],
            [float(r["t_day"]) for r in data if r["method"] == m][::EVERY]) for m in COL}

fig, ax = plt.subplots(figsize=(5.4, 5.4), dpi=100)
ax.set_xlim(-4.6, 4.6)
ax.set_ylim(-4.6, 4.6)
ax.set_aspect("equal")
ax.set_xlabel("x [AU]")
ax.set_ylabel("y [AU]")
ax.plot(0, 0, "*", ms=14, color="#eda100")
lines = {m: ax.plot([], [], color=c, lw=2 if m == "Exact" else 1.2, ls="--" if m == "Exact" else "-", label=m)[0]
         for m, c in COL.items()}
dots = {m: ax.plot([], [], "o", color=c, ms=5)[0] for m, c in COL.items()}
title = ax.set_title("")
ax.legend(loc="upper right", fontsize=8, frameon=False)


def update(k):
    for m in COL:
        x, y, t = traj[m]
        lines[m].set_data(x[:k + 1], y[:k + 1])
        dots[m].set_data([x[k]], [y[k]])
    title.set_text(f"Mars orbit, dt = 8 day   t = {traj['Exact'][2][k] / 365.25:5.1f} year")
    return list(lines.values()) + list(dots.values()) + [title]


n = len(traj["Exact"][0])
anim = FuncAnimation(fig, update, frames=n, interval=40, blit=False)
anim.save(ROOT / "results" / "demo_orbits.gif", writer=PillowWriter(fps=25))
print("saved demo_orbits.gif,", n, "frames")
