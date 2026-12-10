// Mars planner: when is Mars closest to Earth, and when should a spacecraft leave for Mars?
//   mars_planner [--from YYYY-MM-DD] [--to YYYY-MM-DD]
// --from only limits what is printed; results/csv always covers 2016-01-01 .. --to (used by the figures).
// 1. Simulate the Sun and all 8 planets (RK4, dt = 0.25 day) from the JPL state on 2016-01-01.
// 2. Closest approaches: minima of the Earth-Mars distance, found with the lecture-3 central difference.
// 3. Launch windows (Hohmann transfer): Mars must lead Earth by the angle it cannot cover during the trip.
// Predictions inside 2016-2032 are graded against JPL Horizons (data/mars_geo_daily.csv).
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>
#include "constants.h"
#include "data_io.h"
#include "julian_date.h"
#include "minima.h"
#include "solar_system.h"
#include "transfer.h"

namespace {

const double DT = 0.25;                       // day, RK4 (Q4: error floor already reached at dt = 1 day)
const double MATCH_WINDOW_DAYS = 30;          // a JPL minimum this close in time is "the same" approach
const double EARTH_ORBIT_AU = 1.0;            // Hohmann transfer assumes circular orbits (1 AU and Mars' a)

struct Options {
    double jd_from = phys::JD_START;
    double jd_to = calendar_to_jd(2033, 1, 1);
};

bool parse_args(int argc, char** argv, Options& o) {
    if (argc % 2 == 0) {                                // every option needs a value
        std::fprintf(stderr, "usage: mars_planner [--from YYYY-MM-DD] [--to YYYY-MM-DD]\n");
        return false;
    }
    for (int i = 1; i + 1 < argc; i += 2) {
        double jd = parse_date(argv[i + 1]);
        if (std::isnan(jd)) { std::fprintf(stderr, "bad date: %s (use YYYY-MM-DD)\n", argv[i + 1]); return false; }
        if (!std::strcmp(argv[i], "--from")) o.jd_from = jd;
        else if (!std::strcmp(argv[i], "--to")) o.jd_to = jd;
        else { std::fprintf(stderr, "unknown option %s\n", argv[i]); return false; }
    }
    if (o.jd_from < phys::JD_START || o.jd_to <= o.jd_from) {
        std::fprintf(stderr, "dates must satisfy 2016-01-01 <= from < to\n");
        return false;
    }
    return true;
}

double wrap180(double deg) { return std::remainder(deg, 360.0); }

// Daily Earth-Mars geometry from the n-body simulation (index = days since 2016-01-01)
struct Track {
    std::vector<double> dist_au;      // Earth-Mars distance
    std::vector<double> phase_deg;    // Mars' heliocentric longitude minus Earth's, in (-180, 180]
};

Track simulate(const Options& opt) {
    SolarSystem sys({"Sun", "Mars", "Jupiter", "Saturn", "EarthMoon", "Venus", "Mercury", "Uranus", "Neptune"});
    int days = static_cast<int>(std::lround(opt.jd_to - phys::JD_START));
    Track t;
    CsvWriter track(result_path("planner_track.csv"), "day,jd,earth_x,earth_y,mars_x,mars_y,dist_km");
    for (int d = 0; d <= days; ++d) {
        if (d > 0) sys.advance(Method::RK4, DT, 1.0);
        Vec3<double> sun = sys.position("Sun");
        Vec3<double> e = sys.position("EarthMoon") - sun, m = sys.position("Mars") - sun;   // heliocentric
        t.dist_au.push_back((m - e).norm());
        t.phase_deg.push_back(wrap180((std::atan2(m.y(), m.x()) - std::atan2(e.y(), e.x())) * phys::DEG));
        track.row({double(d), phys::JD_START + d, e.x(), e.y(), m.x(), m.y(), t.dist_au.back() * phys::AU_KM});
    }
    return t;
}

// Closest approaches (minima of the distance), each matched with the JPL minimum and graded
void report_approaches(const Track& t, const Options& opt) {
    Ephemeris geo = read_ephemeris(data_path("mars_geo_daily.csv"));
    std::vector<double> jpl_dist;
    for (const auto& r : geo.r) jpl_dist.push_back(r.norm());
    std::vector<Extremum> sim_min = find_minima(t.dist_au), jpl_min = find_minima(jpl_dist);

    std::printf("\nMars closest approaches  (simulation: Sun + 8 planets, RK4)\n");
    std::printf("%-17s %13s | %-17s %13s | %8s %10s\n", "simulated", "distance", "JPL Horizons", "distance",
                "dt [h]", "dd [km]");
    CsvWriter appr(result_path("planner_approaches.csv"),
                   "jd_sim,dist_km_sim,jd_jpl,dist_km_jpl,time_err_hours,dist_err_km");
    for (const auto& s : sim_min) {
        double jd = phys::JD_START + s.t;
        bool show = jd >= opt.jd_from;                      // --from limits the screen output, not the CSV
        const Extremum* match = nullptr;
        for (const auto& j : jpl_min)
            if (std::abs(j.t - s.t) < MATCH_WINDOW_DAYS) match = &j;
        if (match) {
            double jd_j = geo.jd[0] + match->t;
            double dh = (jd - jd_j) * 24, dkm = (s.value - match->value) * phys::AU_KM;
            appr.row({jd, s.value * phys::AU_KM, jd_j, match->value * phys::AU_KM, dh, dkm});
            if (show) std::printf("%-17s %10.2f Mkm | %-17s %10.2f Mkm | %8.2f %10.0f\n", jd_to_string(jd).c_str(),
                        s.value * phys::AU_KM / 1e6, jd_to_string(jd_j).c_str(), match->value * phys::AU_KM / 1e6, dh, dkm);
        } else {
            appr.row({jd, s.value * phys::AU_KM, NAN, NAN, NAN, NAN});
            if (show) std::printf("%-17s %10.2f Mkm | (outside JPL data)\n", jd_to_string(jd).c_str(), s.value * phys::AU_KM / 1e6);
        }
    }
}

// Launch windows: Mars' lead angle shrinks with time (Earth is faster); a window is where it crosses `lead`
std::vector<double> launch_windows(const Track& t, double lead) {
    std::vector<double> jd;
    const auto& p = t.phase_deg;
    for (size_t d = 1; d < p.size(); ++d)
        if (p[d - 1] >= lead && p[d] < lead) {
            double frac = (p[d - 1] - lead) / (p[d - 1] - p[d]);     // linear interpolation inside the day
            jd.push_back(phys::JD_START + d - 1 + frac);
        }
    return jd;
}

void report_windows(const std::vector<double>& windows, double trip, double lead, const Options& opt) {
    std::printf("\nHohmann transfer Earth -> Mars: %.0f days, Mars must lead Earth by %.1f deg at launch\n", trip, lead);
    std::printf("%-17s %-17s %8s\n", "launch window", "arrival", "phase");
    CsvWriter win(result_path("planner_launch.csv"), "jd_launch,jd_arrival,phase_deg");
    for (double jd : windows) {
        win.row({jd, jd + trip, lead});                 // the CSV always keeps the whole period
        if (jd < opt.jd_from) continue;
        std::printf("%-17s %-17s %7.1f\n", jd_to_string(jd).c_str(), jd_to_string(jd + trip).c_str(), lead);
    }
}

// Real missions vs the nearest computed window (launch and arrival dates)
void compare_missions(const std::vector<double>& windows, double trip) {
    auto launches = read_csv_text(data_path("mars_launches.csv"));
    std::printf("\nReal missions vs the nearest computed Hohmann window\n");
    std::printf("  %-34s %-10s %-10s %8s | %-10s %-10s %8s\n", "mission", "launch", "window", "diff", "arrival",
                "Hohmann", "diff");
    CsvWriter cmp(result_path("planner_missions.csv"),
                  "mission,jd_launch,jd_window,launch_diff_days,jd_arrival,jd_hohmann_arrival,arrival_diff_days");
    for (const auto& row : launches) {
        double jd_l = parse_date(row[1]), jd_a = parse_date(row[2]);
        double best = NAN;
        for (double jd_w : windows)
            if (std::isnan(best) || std::abs(jd_w - jd_l) < std::abs(best - jd_l)) best = jd_w;
        double jd_h = best + trip;
        cmp.row_tagged("\"" + row[0] + "\"", {jd_l, best, jd_l - best, jd_a, jd_h, jd_a - jd_h});
        std::printf("  %-34s %-10s %-10s %+7.0fd | %-10s %-10s %+7.0fd\n", row[0].c_str(), row[1].c_str(),
                    jd_to_string(best).substr(0, 10).c_str(), jd_l - best, row[2].c_str(),
                    jd_to_string(jd_h).substr(0, 10).c_str(), jd_a - jd_h);
    }
}

}  // namespace

int main(int argc, char** argv) try {
    Options opt;
    if (!parse_args(argc, argv, opt)) return 1;
    Track track = simulate(opt);
    report_approaches(track, opt);
    Hohmann h = hohmann(EARTH_ORBIT_AU, phys::MARS_A_J2000_AU, phys::GM_SUN);
    std::vector<double> windows = launch_windows(track, h.lead_deg);
    report_windows(windows, h.trip_days, h.lead_deg, opt);
    compare_missions(windows, h.trip_days);
    std::printf("\nwrote results/csv/planner_*.csv\n");
    return 0;
} catch (const std::exception& e) {                       // e.g. data/ not found, unreadable CSV
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
