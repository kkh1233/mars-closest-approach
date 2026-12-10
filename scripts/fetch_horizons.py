"""Download the input data from NASA JPL Horizons once and save it under data/.

After this runs, every experiment works offline from the CSV files.
Source: JPL Horizons API, https://ssd-api.jpl.nasa.gov/doc/horizons.html
Usage:  python scripts/fetch_horizons.py
"""
import csv
import pathlib
import requests

API = "https://ssd.jpl.nasa.gov/api/horizons.api"
ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA, RAW = ROOT / "data", ROOT / "data" / "raw"

T0, T1 = "2016-01-01", "2026-01-01"          # 10 years of Mars data, daily
HELIO, BARY = "500@10", "500@0"              # Sun center / solar-system barycenter
# Bodies for the n-body run (system barycenters for planets with moons)
NBODY = {"Sun": "10", "Mercury": "199", "Venus": "299", "EarthMoon": "3",
         "Mars": "499", "Jupiter": "5", "Saturn": "6", "Uranus": "7", "Neptune": "8"}


def horizons(command, center, start, stop, step, ephem="VECTORS"):
    params = {
        "format": "text", "COMMAND": f"'{command}'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": ephem, "CENTER": f"'{center}'", "START_TIME": f"'{start}'",
        "STOP_TIME": f"'{stop}'", "STEP_SIZE": f"'{step}'", "REF_PLANE": "'ECLIPTIC'",
        "OUT_UNITS": "'AU-D'", "CSV_FORMAT": "'YES'",
    }
    if ephem == "VECTORS":
        params["VEC_TABLE"] = "'2'"          # position + velocity
    r = requests.get(API, params=params, timeout=60)
    r.raise_for_status()
    text = r.text
    if "$$SOE" not in text:
        raise RuntimeError(f"Horizons returned no table for {command}:\n{text[:500]}")
    return text


def table_rows(text):
    body = text.split("$$SOE")[1].split("$$EOE")[0]
    return [[c.strip() for c in line.split(",") if c.strip()] for line in body.strip().splitlines()]


def save_vectors(name, command, center, start, stop, step):
    text = horizons(command, center, start, stop, step)
    (RAW / f"{name}.txt").write_text(text, encoding="utf-8")
    rows = table_rows(text)
    with open(DATA / f"{name}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["jd_tdb", "x_au", "y_au", "z_au", "vx_au_per_day", "vy_au_per_day", "vz_au_per_day"])
        for r in rows:                       # r = [JD, calendar date, X, Y, Z, VX, VY, VZ]
            w.writerow([r[0]] + r[2:8])
    print(f"{name}: {len(rows)} rows")


def save_elements(name, command, start, stop, step):
    text = horizons(command, HELIO, start, stop, step, ephem="ELEMENTS")
    (RAW / f"{name}.txt").write_text(text, encoding="utf-8")
    rows = table_rows(text)
    # ELEMENTS CSV columns: 0 JD, 1 date, 2 EC, 3 QR, 4 IN, 5 OM, 6 W, 7 Tp, 8 N, 9 MA, 10 TA, 11 A, 12 AD, 13 PR
    with open(DATA / f"{name}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["jd_tdb", "e", "a_au", "i_deg", "node_deg", "peri_deg", "period_day"])
        for r in rows:
            w.writerow([r[0], r[2], r[11], r[4], r[5], r[6], r[13]])
    print(f"{name}: {len(rows)} rows")


if __name__ == "__main__":
    RAW.mkdir(parents=True, exist_ok=True)
    # Q1, Q4: Mars around the Sun (truth data), daily
    save_vectors("mars_helio_daily", "499", HELIO, T0, T1, "1 d")
    # Q4 n-body: Mars truth in the barycentric frame + initial states of all bodies
    save_vectors("mars_bary_daily", "499", BARY, T0, T1, "1 d")
    for body, cmd in NBODY.items():
        save_vectors(f"init_bary_{body}", cmd, BARY, T0, "2016-01-02", "1 d")
    # Q1 reference: Mars osculating elements every 30 days
    save_elements("mars_elements_30d", "499", T0, T1, "30 d")
    # Planner truth: Mars seen from the geocenter (Earth-Mars distance), 2016-2032, daily
    save_vectors("mars_geo_daily", "499", "500@399", T0, "2033-01-01", "1 d")
