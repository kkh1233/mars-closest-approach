"""Demo animation for the Mars planner: Earth and Mars around the Sun, 2016-2033.
The Earth-Mars line turns bold near each closest approach, and the distance is shown on screen.
Input : results/csv/planner_track.csv, planner_approaches.csv   Output: results/demo_planner.gif
"""
import csv
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

ROOT = pathlib.Path(__file__).resolve().parents[1]
JD0 = 2457388.5                     # 2016-01-01
EVERY = 10                          # one frame every 10 days


def jd_to_date(jd):
    from datetime import datetime, timedelta
    return (datetime(2016, 1, 1) + timedelta(days=jd - JD0)).strftime("%Y-%m-%d")


with open(ROOT / "results" / "csv" / "planner_track.csv", newline="") as f:
    tr = list(csv.DictReader(f))
with open(ROOT / "results" / "csv" / "planner_approaches.csv", newline="") as f:
    appr = [float(r["jd_sim"]) for r in csv.DictReader(f)]

ex, ey = [float(r["earth_x"]) for r in tr], [float(r["earth_y"]) for r in tr]
mx, my = [float(r["mars_x"]) for r in tr], [float(r["mars_y"]) for r in tr]
dist = [float(r["dist_km"]) / 1e6 for r in tr]
frames = list(range(0, len(tr), EVERY))

fig, ax = plt.subplots(figsize=(5.6, 5.6), dpi=100)
ax.set_xlim(-1.8, 1.8)
ax.set_ylim(-1.8, 1.8)
ax.set_aspect("equal")
ax.set_xlabel("x [AU] (heliocentric)")
ax.set_ylabel("y [AU]")
ax.plot(ex[:366], ey[:366], color="#2a78d6", lw=0.6, alpha=0.4)
ax.plot(mx[:688], my[:688], color="#eb6834", lw=0.6, alpha=0.4)
ax.plot(0, 0, "*", ms=16, color="#eda100")
earth, = ax.plot([], [], "o", color="#2a78d6", ms=8, label="Earth")
mars, = ax.plot([], [], "o", color="#eb6834", ms=7, label="Mars")
link, = ax.plot([], [], color="#333333", lw=1)
text = ax.text(-1.7, 1.55, "", fontsize=10, family="monospace")
ax.legend(loc="lower right", frameon=False, fontsize=9)
ax.set_title("Mars planner: Earth-Mars distance (simulation)")


def update(i):
    k = frames[i]
    earth.set_data([ex[k]], [ey[k]])
    mars.set_data([mx[k]], [my[k]])
    link.set_data([ex[k], mx[k]], [ey[k], my[k]])
    near = min(abs(JD0 + k - a) for a in appr) < 15
    link.set_linewidth(3 if near else 1)
    link.set_color("#d62728" if near else "#333333")
    msg = f"{jd_to_date(JD0 + k)}\ndistance {dist[k]:6.1f} million km"
    if near:
        msg += "\n<< closest approach"
    text.set_text(msg)
    return earth, mars, link, text


anim = FuncAnimation(fig, update, frames=len(frames), interval=50)
anim.save(ROOT / "results" / "demo_planner.gif", writer=PillowWriter(fps=20))
print("saved demo_planner.gif,", len(frames), "frames")
