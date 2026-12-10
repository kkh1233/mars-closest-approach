// Q4. Starting from the state on 2016-01-01, how well can we predict Mars 1-10 years later?
//  (A) two-body, heliocentric: Sun + Mars only (exact Kepler solution)
//  (B) n-body, barycentric: add planets one by one -> shows WHICH missing force causes the error
//  (C) extra (not in the requirement doc): LSM only - fitted ellipse + mean motion from a line fit, no integration
// Truth: JPL Horizons daily positions. Outputs (results/csv/): q4_error_vs_time.csv, q4_summary.csv, q4_dt.csv
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <map>
#include <string>
#include <vector>
#include "constants.h"
#include "data_io.h"
#include "integrators.h"
#include "kepler.h"
#include "lsm.h"
#include "solar_system.h"

namespace {

const double KM = phys::AU_KM;
const int YEAR = 365;                                       // days, for the summary table
const int CHECK_YEARS[] = {1, 2, 5, 10};
const int FIT_DAYS = 687;                                   // (C) uses one Mars year of positions
const double NBODY_DT = 0.25;                               // day, RK4 (dt_study: error floor already reached)
const double DT_STUDY[] = {0.0625, 0.125, 0.25, 0.5, 1.0};  // day

// Integrate the first n bodies of body_catalog() in the barycentric frame; Mars position for every day
std::vector<Eigen::Vector3d> nbody_mars(size_t n_bodies, Method m, double dt, int days) {
    std::vector<std::string> names;
    for (size_t i = 0; i < n_bodies; ++i) names.push_back(body_catalog()[i].name);
    SolarSystem sys(names);
    std::vector<Eigen::Vector3d> out = {sys.position("Mars")};
    for (int d = 1; d < days; ++d) {
        sys.advance(m, dt, 1.0);
        out.push_back(sys.position("Mars"));
    }
    return out;
}

// (C) LSM-only prediction: plane (SVD) + conic (normal equation) + mean anomaly line M = n t + M0
std::vector<Eigen::Vector3d> lsm_only(const Ephemeris& helio, int days, double& n_fit) {
    std::vector<Eigen::Vector3d> pts(helio.r.begin(), helio.r.begin() + FIT_DAYS);
    Eigen::Vector3d nrm = fit_plane_normal(pts), u, w;
    plane_basis(nrm, u, w);
    std::vector<double> x, y;
    for (const auto& p : pts) { x.push_back(p.dot(u)); y.push_back(p.dot(w)); }
    EllipseFit f = fit_conic(x, y, Solver::NormalEquation);
    // ellipse frame: X axis from the centre toward the focus (Sun) = toward perihelion
    Eigen::Vector2d c(f.cx, f.cy), ex = -c.normalized(), ey(-ex.y(), ex.x());
    std::vector<double> t, M;
    double prev = 0, turns = 0;
    for (int i = 0; i < FIT_DAYS; ++i) {
        Eigen::Vector2d q = Eigen::Vector2d(x[i], y[i]) - c;
        double E = std::atan2(q.dot(ey) / f.b, q.dot(ex) / f.a);           // eccentric anomaly
        double Mi = E - f.e * std::sin(E);                                  // Kepler's equation
        if (i > 0 && Mi + turns < prev - phys::PI) turns += 2 * phys::PI;   // unwrap the angle
        prev = Mi + turns;
        t.push_back(i);
        M.push_back(prev);
    }
    Eigen::VectorXd line = polyfit(t, M, 1);                                // lecture 4: straight-line LSM
    n_fit = line(1);
    std::vector<Eigen::Vector3d> out;
    for (int d = 0; d < days; ++d) {
        double E = solve_kepler(line(0) + line(1) * d, f.e);
        Eigen::Vector2d q = c + f.a * std::cos(E) * ex + f.b * std::sin(E) * ey;
        out.push_back(q.x() * u + q.y() * w);
    }
    return out;
}

double err_km(const Eigen::Vector3d& a, const Eigen::Vector3d& b) { return (a - b).norm() * KM; }

// (A) two-body, heliocentric: exact Kepler solution from the JPL state on 2016-01-01
std::vector<Eigen::Vector3d> two_body(const Ephemeris& helio, int days) {
    KeplerOrbit k(helio.r[0], helio.v[0], phys::GM_SUN + phys::GM_MARS);
    std::vector<Eigen::Vector3d> out;
    Eigen::Vector3d r, v;
    for (int d = 0; d < days; ++d) { k.propagate(d, r, v); out.push_back(r); }
    return out;
}

struct Prediction {
    std::vector<Eigen::Vector3d> mars;   // predicted Mars position per day
    const Ephemeris* truth;              // JPL positions in the same frame
};

// Error over time (every 5 days) and at 1, 2, 5, 10 years for every model
void report_errors(const std::map<std::string, Prediction>& pred, int days) {
    CsvWriter series(result_path("q4_error_vs_time.csv"), "model,day,err_km");
    CsvWriter summary(result_path("q4_summary.csv"), "model,err_1y_km,err_2y_km,err_5y_km,err_10y_km");
    for (const auto& [name, p] : pred) {
        const auto& tr = p.truth->r;
        for (int d = 0; d < days; d += 5) series.row_tagged(name, {double(d), err_km(p.mars[d], tr[d])});
        std::vector<double> row;
        for (int y : CHECK_YEARS) {
            int d = std::min(y * YEAR, days - 1);
            row.push_back(err_km(p.mars[d], tr[d]));
        }
        summary.row_tagged(name, row);
        std::printf("%-20s 1y %10.0f km | 2y %10.0f km | 5y %11.0f km | 10y %11.0f km\n", name.c_str(), row[0],
                    row[1], row[2], row[3]);
    }
}

// dt does not remove the error once the model is wrong: full n-body, 10-year error vs dt and method
void dt_study(const Ephemeris& bary, int days) {
    CsvWriter out(result_path("q4_dt.csv"), "method,dt_day,err_10y_km");
    for (Method m : {Method::RK4, Method::Verlet})
        for (double dt : DT_STUDY) {
            auto p = nbody_mars(body_catalog().size(), m, dt, days);
            double e = err_km(p.back(), bary.r.back());
            out.row_tagged(method_name(m), {dt, e});
            std::printf("  all planets %-6s dt=%.4f day -> 10-year error %.0f km\n", method_name(m), dt, e);
        }
}

}  // namespace

int main() try {
    Ephemeris helio = read_ephemeris(data_path("mars_helio_daily.csv"));
    Ephemeris bary = read_ephemeris(data_path("mars_bary_daily.csv"));
    const int DAYS = static_cast<int>(helio.r.size());

    std::map<std::string, Prediction> pred;
    pred["2body_helio"] = {two_body(helio, DAYS), &helio};
    // (B) n-body, barycentric; bodies added in order of their pull on Mars
    const std::vector<std::pair<std::string, size_t>> NBODY_RUNS = {
        {"nbody_Sun+Mars", 2}, {"nbody_+Jupiter", 3}, {"nbody_+Saturn", 4}, {"nbody_+EarthMoon", 5},
        {"nbody_all_planets", body_catalog().size()}};
    for (const auto& [name, n] : NBODY_RUNS) pred[name] = {nbody_mars(n, Method::RK4, NBODY_DT, DAYS), &bary};
    // (C) LSM only
    double n_fit = 0;
    pred["lsm_only"] = {lsm_only(helio, DAYS, n_fit), &helio};
    std::printf("LSM mean motion n = %.8f rad/day -> period %.3f days (NASA 686.980)\n", n_fit, 2 * phys::PI / n_fit);

    report_errors(pred, DAYS);
    dt_study(bary, DAYS);
    std::printf("wrote results/csv/q4_*.csv\n");
    return 0;
} catch (const std::exception& e) {                       // e.g. data/ not found, unreadable CSV
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
