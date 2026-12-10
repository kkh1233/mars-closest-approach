// Q3. How do the integration method and dt change the accuracy of the Mars orbit?
// Reference = exact Kepler solution from the same initial state (JPL Mars state on 2016-01-01).
// Outputs (results/csv/):
//   q3_convergence.csv   error / SNR / run time for every method, dt, float and double
//   q3_orders.csv        measured order of accuracy (slope of log error vs log dt, fitted by LSM)
//   q3_conservation.csv  energy and angular momentum drift over 50 orbits
//   q3_traj.csv          orbit points for the demo animation
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>
#include "constants.h"
#include "data_io.h"
#include "integrators.h"
#include "kepler.h"
#include "lsm.h"

namespace {

const double MU = phys::GM_SUN + phys::GM_MARS;        // two-body problem: G (M_sun + m_mars)
const double T_TOTAL = 1280.0;                          // days (~1.9 Mars orbits), divisible by every dt below
// powers of two from 1/1024 day to 32 days (Euler needs very small dt to reach its asymptotic region)
const std::vector<double> DT_LIST = {1.0 / 1024, 1.0 / 512, 1.0 / 256, 1.0 / 128, 1.0 / 64, 1.0 / 32, 1.0 / 16,
                                     1.0 / 8, 0.25, 0.5, 1, 2, 4, 8, 16, 32};

struct RunResult {
    double final_err;   // |r_num - r_exact| at T_TOTAL [AU]
    double snr_db;      // lecture 3: SNR = 10 log10(signal power / error power) over the whole path
    double time_s;      // median run time of the integration only
};

// Mars alone around a fixed Sun, starting from the JPL state of the reference orbit
template <typename T>
State<T> start_state(const KeplerOrbit& ref) {
    State<T> s;
    s.r = {ref.r0.cast<T>()};
    s.v = {ref.v0.cast<T>()};
    return s;
}

// Integrate and compare every step with the exact solution
template <typename T>
RunResult run_accuracy(Method m, const KeplerOrbit& ref, double dt) {
    State<T> s = start_state<T>(ref);
    CentralGravity<T> g{static_cast<T>(MU)};
    long steps = std::lround(T_TOTAL / dt);
    double signal = 0, noise = 0;
    Eigen::Vector3d re, ve;
    for (long k = 1; k <= steps; ++k) {
        step(m, s, static_cast<T>(dt), g);
        ref.propagate(k * dt, re, ve);
        signal += re.squaredNorm();
        noise += (s.r[0].template cast<double>() - re).squaredNorm();
    }
    RunResult out{};
    out.final_err = (s.r[0].template cast<double>() - re).norm();
    out.snr_db = 10 * std::log10(signal / noise);
    return out;
}

// Integration only (no reference calls), repeated, median of 5 trials
template <typename T>
double run_time(Method m, const KeplerOrbit& ref, double dt) {
    using clock = std::chrono::steady_clock;
    long steps = std::lround(T_TOTAL / dt);
    int reps = std::max(1L, 200000L / steps);           // keep each trial long enough to time
    std::vector<double> trials;
    volatile double sink = 0;                           // stops the compiler from removing the loop
    for (int trial = 0; trial < 5; ++trial) {
        auto t0 = clock::now();
        for (int rep = 0; rep < reps; ++rep) {
            State<T> s = start_state<T>(ref);
            CentralGravity<T> g{static_cast<T>(MU)};
            for (long k = 0; k < steps; ++k) step(m, s, static_cast<T>(dt), g);
            sink = sink + static_cast<double>(s.r[0].x());
        }
        trials.push_back(std::chrono::duration<double>(clock::now() - t0).count() / reps);
    }
    std::sort(trials.begin(), trials.end());
    return trials[2];
}

template <typename T>
void convergence(const char* type, const KeplerOrbit& ref, CsvWriter& out, CsvWriter& orders) {
    for (Method m : ALL_METHODS) {
        std::vector<double> logdt, logerr;
        for (double dt : DT_LIST) {
            RunResult r = run_accuracy<T>(m, ref, dt);
            r.time_s = run_time<T>(m, ref, dt);
            out.row_tagged(std::string(type) + "," + method_name(m),
                           {dt, static_cast<double>(std::lround(T_TOTAL / dt)), r.final_err, r.snr_db, r.time_s,
                            static_cast<double>(evals_per_step(m))});
            std::printf("%-6s %-6s dt=%8.4f  err=%.3e AU  SNR=%6.1f dB  time=%.2e s\n", type, method_name(m), dt,
                        r.final_err, r.snr_db, r.time_s);
            // order fit uses the clean region: above round-off, below "orbit destroyed"
            double floor = std::is_same<T, float>::value ? 1e-4 : 1e-11;
            if (r.final_err > floor && r.final_err < 1e-1) {
                logdt.push_back(std::log10(dt));
                logerr.push_back(std::log10(r.final_err));
            }
        }
        double slope = NAN;
        if (logdt.size() >= 3) slope = polyfit(logdt, logerr, 1)(1);    // lecture 4 LSM on a log-log line
        orders.row_tagged(std::string(type) + "," + method_name(m),
                          {slope, static_cast<double>(method_order(m)), static_cast<double>(logdt.size())});
        std::printf("  -> %s %s measured order %.3f (theory %d, %zu points)\n", type, method_name(m), slope,
                    method_order(m), logdt.size());
    }
}

// Energy / angular-momentum drift over many orbits at a fixed dt
void conservation(const KeplerOrbit& ref) {
    const double dt = 4.0, t_end = 50 * ref.period();
    CsvWriter out(result_path("q3_conservation.csv"), "method,t_day,dE_rel,dh_rel,r_au");
    double E0 = orbital_energy(ref.r0, ref.v0, MU), h0 = angular_momentum(ref.r0, ref.v0).norm();
    for (Method m : ALL_METHODS) {
        State<double> s = start_state<double>(ref);
        CentralGravity<double> g{MU};
        long steps = std::lround(t_end / dt);
        for (long k = 1; k <= steps; ++k) {
            step(m, s, dt, g);
            if (k % 10 == 0) {
                double E = orbital_energy(s.r[0], s.v[0], MU), h = angular_momentum(s.r[0], s.v[0]).norm();
                out.row_tagged(method_name(m), {k * dt, (E - E0) / std::abs(E0), (h - h0) / h0, s.r[0].norm()});
            }
        }
    }
}

// Orbit points for the animation: 10 orbits, dt = 8 days, plus the exact orbit
void trajectories(const KeplerOrbit& ref) {
    const double dt = 8.0, t_end = 10 * ref.period();
    CsvWriter out(result_path("q3_traj.csv"), "method,t_day,x_au,y_au");
    long steps = std::lround(t_end / dt);
    for (Method m : ALL_METHODS) {
        State<double> s = start_state<double>(ref);
        CentralGravity<double> g{MU};
        for (long k = 0; k <= steps; ++k) {
            out.row_tagged(method_name(m), {k * dt, s.r[0].x(), s.r[0].y()});
            step(m, s, dt, g);
        }
    }
    Eigen::Vector3d r, v;
    for (long k = 0; k <= steps; ++k) {
        ref.propagate(k * dt, r, v);
        out.row_tagged("Exact", {k * dt, r.x(), r.y()});
    }
}

}  // namespace

int main() try {
    Ephemeris mars = read_ephemeris(data_path("mars_helio_daily.csv"));
    KeplerOrbit ref(mars.r[0], mars.v[0], MU);
    std::printf("Mars initial state (JPL, 2016-01-01): a = %.6f AU, e = %.6f, T = %.2f days\n\n", ref.a, ref.e,
                ref.period());

    CsvWriter conv(result_path("q3_convergence.csv"), "type,method,dt_day,steps,final_err_au,snr_db,time_s,evals_per_step");
    CsvWriter orders(result_path("q3_orders.csv"), "type,method,measured_order,theory_order,points_used");
    convergence<double>("double", ref, conv, orders);
    convergence<float>("float", ref, conv, orders);
    conservation(ref);
    trajectories(ref);
    std::printf("\nwrote results/csv/q3_*.csv\n");
    return 0;
} catch (const std::exception& e) {                       // e.g. data/ not found, unreadable CSV
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
}
