// Q1. Can least squares alone recover Mars' orbit from real JPL positions? (lecture 4)
// Step 1: plane through the Sun fitted by SVD (orbit is tilted ~1.85 deg from the ecliptic)
// Step 2: conic A x^2 + B xy + C y^2 + D x + E y = 1 in the orbit plane, solved by the normal equation
// Reference: NASA Mars Fact Sheet (J2000 mean elements) and JPL osculating elements over the same window.
// Outputs (results/csv/): q1_base.csv, q1_points.csv, q1_coverage.csv, q1_sampling.csv, q1_noise.csv, q1_units.csv
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <random>
#include <vector>
#include "constants.h"
#include "data_io.h"
#include "lsm.h"

namespace {

// NASA Mars Fact Sheet (J2000): inclination, longitude of the ascending node, sidereal period
const double MARS_I_J2000_DEG = 1.85061;
const double MARS_NODE_J2000_DEG = 49.57854;
const double MARS_PERIOD_DAY = 686.980;
const int ORBIT_DAYS = static_cast<int>(std::lround(MARS_PERIOD_DAY));   // one Mars year of daily points

// Experiment settings
const std::vector<double> COVERAGE_FRACTIONS = {0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0};
const std::vector<int> SAMPLE_EVERY_DAYS = {1, 2, 5, 10, 20, 40, 80, 120};
const std::vector<double> NOISE_COVERAGE = {0.25, 1.0};
const std::vector<double> NOISE_SIGMA_AU = {1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2};
const int NOISE_TRIALS = 30;
const unsigned NOISE_SEED = 2026;                  // fixed seed -> the same numbers on every run

const Solver SOLVERS[] = {Solver::NormalEquation, Solver::QR, Solver::SVD};

std::vector<Eigen::Vector3d> take(const Ephemeris& eph, int start, int length_days, int every) {
    std::vector<Eigen::Vector3d> pts;
    for (int i = start; i < start + length_days && i < static_cast<int>(eph.r.size()); i += every) pts.push_back(eph.r[i]);
    return pts;
}

// project 3-D points onto the fitted orbit plane -> in-plane coordinates (x, y)
void to_plane(const std::vector<Eigen::Vector3d>& pts, const Eigen::Vector3d& n, std::vector<double>& x,
              std::vector<double>& y) {
    Eigen::Vector3d u, w;
    plane_basis(n, u, w);
    x.clear();
    y.clear();
    for (const auto& p : pts) {
        x.push_back(p.dot(u));
        y.push_back(p.dot(w));
    }
}

struct OrbitFit {
    double inc_deg, node_deg;
    EllipseFit e;
};

// scale: multiply the coordinates before the fit (unit experiment), results are converted back to AU
OrbitFit fit_orbit(const std::vector<Eigen::Vector3d>& pts, Solver s, double scale = 1.0) {
    OrbitFit f{};
    Eigen::Vector3d n = fit_plane_normal(pts);
    f.inc_deg = std::acos(n.z()) * phys::DEG;
    f.node_deg = std::fmod(std::atan2(n.x(), -n.y()) * phys::DEG + 360, 360);   // node direction = z x n
    std::vector<double> x, y;
    to_plane(pts, n, x, y);
    for (auto& v : x) v *= scale;
    for (auto& v : y) v *= scale;
    f.e = fit_conic(x, y, s);
    f.e.a /= scale;
    f.e.b /= scale;
    f.e.focus_offset /= scale;
    return f;
}

double a_rel_err(const OrbitFit& f) { return (f.e.a - phys::MARS_A_J2000_AU) / phys::MARS_A_J2000_AU; }
double e_abs_err(const OrbitFit& f) { return f.e.e - phys::MARS_E_J2000; }

// mean osculating a and e of the JPL element rows inside [jd0, jd1]
void osculating_mean(const std::vector<std::vector<double>>& el, double jd0, double jd1, double& a, double& e) {
    a = e = 0;
    int n = 0;
    for (const auto& r : el)
        if (r[0] >= jd0 && r[0] <= jd1) { e += r[1]; a += r[2]; ++n; }
    a /= n;
    e /= n;
}

// one full orbit, daily points, all three solvers + the in-plane points for the figure
void base_fit(const Ephemeris& mars, const std::vector<std::vector<double>>& elements) {
    auto pts = take(mars, 0, ORBIT_DAYS, 1);
    double a_osc, e_osc;
    osculating_mean(elements, mars.jd[0], mars.jd[ORBIT_DAYS - 1], a_osc, e_osc);
    CsvWriter out(result_path("q1_base.csv"),
                  "solver,a_au,e,inc_deg,node_deg,focus_offset_au,a_times_e,cond_X,rms_residual,"
                  "a_err_vs_factsheet,e_err_vs_factsheet,a_err_vs_osculating,e_err_vs_osculating");
    std::printf("One orbit (%d daily points). Fact sheet a=%.8f e=%.8f | osculating mean a=%.8f e=%.8f\n", ORBIT_DAYS,
                phys::MARS_A_J2000_AU, phys::MARS_E_J2000, a_osc, e_osc);
    for (Solver s : SOLVERS) {
        OrbitFit f = fit_orbit(pts, s);
        out.row_tagged(solver_name(s), {f.e.a, f.e.e, f.inc_deg, f.node_deg, f.e.focus_offset, f.e.a * f.e.e, f.e.cond,
                                        f.e.rms_residual, f.e.a - phys::MARS_A_J2000_AU, e_abs_err(f), f.e.a - a_osc,
                                        f.e.e - e_osc});
        std::printf("  %-15s a=%.8f e=%.8f i=%.5f node=%.4f | focus offset %.6f vs a*e %.6f | cond %.2e\n",
                    solver_name(s), f.e.a, f.e.e, f.inc_deg, f.node_deg, f.e.focus_offset, f.e.a * f.e.e, f.e.cond);
    }
    std::printf("  Fact sheet i=%.5f node=%.5f\n", MARS_I_J2000_DEG, MARS_NODE_J2000_DEG);

    std::vector<double> x, y;
    to_plane(pts, fit_plane_normal(pts), x, y);
    CsvWriter p(result_path("q1_points.csv"), "x_au,y_au");
    for (size_t i = 0; i < x.size(); ++i) p.row({x[i], y[i]});
}

// (a) how much of the orbit must we see?
void coverage_sweep(const Ephemeris& mars) {
    CsvWriter out(result_path("q1_coverage.csv"), "solver,days,coverage,a_au,e,a_rel_err,e_abs_err,cond_X");
    for (double frac : COVERAGE_FRACTIONS) {
        int days = static_cast<int>(std::lround(frac * ORBIT_DAYS));
        auto pts = take(mars, 0, days, 1);
        for (Solver s : SOLVERS) {
            OrbitFit f = fit_orbit(pts, s);
            out.row_tagged(solver_name(s), {double(days), frac, f.e.a, f.e.e, a_rel_err(f), e_abs_err(f), f.e.cond});
        }
    }
}

// (b) fewer points over one orbit
void sampling_sweep(const Ephemeris& mars) {
    CsvWriter out(result_path("q1_sampling.csv"), "every_days,points,a_au,e,a_rel_err,e_abs_err");
    for (int every : SAMPLE_EVERY_DAYS) {
        auto pts = take(mars, 0, ORBIT_DAYS, every);
        OrbitFit f = fit_orbit(pts, Solver::NormalEquation);
        out.row({double(every), double(pts.size()), f.e.a, f.e.e, a_rel_err(f), e_abs_err(f)});
    }
}

// (c) measurement noise: Gaussian error added to every coordinate (lecture 5 random)
void noise_sweep(const Ephemeris& mars) {
    CsvWriter out(result_path("q1_noise.csv"), "coverage,sigma_au,trial,a_au,e,a_rel_err,e_abs_err");
    std::mt19937 gen(NOISE_SEED);
    for (double frac : NOISE_COVERAGE) {
        auto clean = take(mars, 0, static_cast<int>(std::lround(frac * ORBIT_DAYS)), 1);
        for (double sigma : NOISE_SIGMA_AU) {
            std::normal_distribution<double> nd(0.0, sigma);
            for (int trial = 0; trial < NOISE_TRIALS; ++trial) {
                auto noisy = clean;
                for (auto& p : noisy) p += Eigen::Vector3d(nd(gen), nd(gen), nd(gen));
                OrbitFit f = fit_orbit(noisy, Solver::NormalEquation);
                out.row({frac, sigma, double(trial), f.e.a, f.e.e, a_rel_err(f), e_abs_err(f)});
            }
        }
    }
}

// (d) units matter for the normal equation: the same data in AU, 1e6 km and km
void units_check(const Ephemeris& mars) {
    CsvWriter out(result_path("q1_units.csv"), "unit,solver,scale,cond_X,a_au,e,a_rel_err");
    auto pts = take(mars, 0, ORBIT_DAYS, 1);
    struct Unit { const char* name; double scale; };
    for (Unit u : {Unit{"AU", 1.0}, Unit{"1e6 km", phys::AU_KM / 1e6}, Unit{"km", phys::AU_KM}})
        for (Solver s : SOLVERS) {
            OrbitFit f = fit_orbit(pts, s, u.scale);
            out.row_tagged(std::string(u.name) + "," + solver_name(s), {u.scale, f.e.cond, f.e.a, f.e.e, a_rel_err(f)});
            std::printf("  units %-7s %-15s cond(X)=%.2e  a=%.8f  e=%.8f\n", u.name, solver_name(s), f.e.cond, f.e.a,
                        f.e.e);
        }
}

}  // namespace

int main() try {
    Ephemeris mars = read_ephemeris(data_path("mars_helio_daily.csv"));
    auto elements = read_csv(data_path("mars_elements_30d.csv"));
    base_fit(mars, elements);
    coverage_sweep(mars);
    sampling_sweep(mars);
    noise_sweep(mars);
    units_check(mars);
    std::printf("wrote results/csv/q1_*.csv\n");
    return 0;
} catch (const std::exception& e) {                       // e.g. data/ not found, unreadable CSV
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
