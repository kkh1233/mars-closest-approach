// Checks on problems with a known answer. Run before any experiment: build/test_core
#include <cmath>
#include <cstdio>
#include <vector>
#include "../src/constants.h"
#include "../src/integrators.h"
#include "../src/julian_date.h"
#include "../src/minima.h"
#include "../src/kepler.h"
#include "../src/lsm.h"
#include "../src/solar_system.h"
#include "../src/transfer.h"

static int g_fail = 0;
#define CHECK(cond, msg)                                                   \
    do {                                                                   \
        bool ok_ = (cond);                                                 \
        std::printf("[%s] %s\n", ok_ ? "PASS" : "FAIL", msg);              \
        if (!ok_) ++g_fail;                                                \
    } while (0)

int main() {
    using phys::GM_SUN;

    // 1. Unit conversion: GM_sun in AU^3/day^2 must equal k^2 (Gaussian gravitational constant k = 0.01720209895)
    CHECK(std::abs(GM_SUN / (0.01720209895 * 0.01720209895) - 1) < 1e-8, "GM_sun [AU^3/day^2] = k^2");

    // 2. Circular orbit at 1 AU: after one period the body is back at the start (RK4, small dt)
    {
        double T = 2 * phys::PI / std::sqrt(GM_SUN);
        int steps = 20000;
        State<double> s;
        s.r = {Vec3<double>(1, 0, 0)};
        s.v = {Vec3<double>(0, std::sqrt(GM_SUN), 0)};
        CentralGravity<double> g{GM_SUN};
        for (int i = 0; i < steps; ++i) step(Method::RK4, s, T / steps, g);
        double err = (s.r[0] - Vec3<double>(1, 0, 0)).norm();
        std::printf("       circular orbit, RK4, 1 period: position error = %.3e AU\n", err);
        CHECK(err < 1e-10, "circular orbit returns to the start (RK4)");
    }

    // 3. Kepler solver: elliptic orbit returns after one period, and matches a fine RK4 run mid-orbit
    {
        Eigen::Vector3d r0(1.38, 0, 0), v0(0, 0.0153, 0.0005);
        KeplerOrbit k(r0, v0, GM_SUN);
        Eigen::Vector3d r, v;
        k.propagate(k.period(), r, v);
        CHECK((r - r0).norm() < 1e-11, "Kepler propagation: back to start after one period");
        k.propagate(3.7 * k.period(), r, v);
        CHECK(std::abs(orbital_energy(r, v, GM_SUN) - orbital_energy(r0, v0, GM_SUN)) < 1e-15,
              "Kepler propagation conserves energy over many orbits");

        double t = 0.37 * k.period();
        int steps = 40000;
        State<double> s;
        s.r = {r0};
        s.v = {v0};
        CentralGravity<double> g{GM_SUN};
        for (int i = 0; i < steps; ++i) step(Method::RK4, s, t / steps, g);
        k.propagate(t, r, v);
        std::printf("       Kepler vs RK4 at t = 0.37 T: %.3e AU\n", (s.r[0] - r).norm());
        CHECK((s.r[0] - r).norm() < 1e-11, "Kepler solution agrees with a fine RK4 integration");
    }

    // 4. Polynomial LSM recovers an exact quadratic (all three solvers)
    {
        std::vector<double> x, y;
        for (int i = 0; i <= 20; ++i) { x.push_back(i * 0.1); y.push_back(1 + 2 * x.back() + 3 * x.back() * x.back()); }
        for (Solver s : {Solver::NormalEquation, Solver::QR, Solver::SVD}) {
            Eigen::VectorXd c = polyfit(x, y, 2, s);
            char msg[96];
            std::snprintf(msg, sizeof msg, "polyfit recovers 1 + 2x + 3x^2 (%s)", solver_name(s));
            CHECK((c - Eigen::Vector3d(1, 2, 3)).norm() < 1e-8, msg);
        }
    }

    // 5. Conic LSM on an exact ellipse with the focus at the origin: recover a, e and the focus position
    {
        double a = 1.5, e = 0.1, rot = 0.7;
        std::vector<double> x, y;
        for (int i = 0; i < 100; ++i) {
            double nu = 2 * phys::PI * i / 100;                 // true anomaly
            double rr = a * (1 - e * e) / (1 + e * std::cos(nu));
            double px = rr * std::cos(nu), py = rr * std::sin(nu);
            x.push_back(std::cos(rot) * px - std::sin(rot) * py);
            y.push_back(std::sin(rot) * px + std::cos(rot) * py);
        }
        for (Solver s : {Solver::NormalEquation, Solver::QR, Solver::SVD}) {
            EllipseFit f = fit_conic(x, y, s);
            char msg[96];
            std::snprintf(msg, sizeof msg, "conic fit: a, e, focus at origin (%s)", solver_name(s));
            CHECK(std::abs(f.a - a) < 1e-9 && std::abs(f.e - e) < 1e-9 && std::abs(f.focus_offset - a * e) < 1e-9, msg);
        }
    }

    // 6. Plane fit: points on a plane tilted 1.85 deg about the x axis
    {
        double inc = 1.85 / phys::DEG;
        std::vector<Eigen::Vector3d> pts;
        for (int i = 0; i < 50; ++i) {
            double t = 2 * phys::PI * i / 50;
            pts.emplace_back(std::cos(t), std::sin(t) * std::cos(inc), std::sin(t) * std::sin(inc));
        }
        Eigen::Vector3d n = fit_plane_normal(pts);
        double inc_fit = std::acos(n.z()) * phys::DEG;
        CHECK(std::abs(inc_fit - 1.85) < 1e-9, "plane fit recovers 1.85 deg inclination");
    }

    // 7. Julian date: 2016-01-01 00:00 = JD 2457388.5 (Horizons), J2000 = 2000-01-01 12:00 = JD 2451545.0
    {
        CHECK(std::abs(calendar_to_jd(2016, 1, 1) - 2457388.5) < 1e-9, "calendar -> JD (2016-01-01)");
        CHECK(std::abs(calendar_to_jd(2000, 1, 1.5) - 2451545.0) < 1e-9, "calendar -> JD (J2000)");
        CHECK(jd_to_string(2458330.5) == "2018-07-31 00:00", "JD -> calendar (2018-07-31)");
    }

    // 8. Minimum finder (central difference): y = (t - 10.3)^2 + 5 sampled at integers -> t = 10.3, y = 5
    {
        std::vector<double> y;
        for (int t = 0; t < 30; ++t) y.push_back((t - 10.3) * (t - 10.3) + 5);
        auto m = find_minima(y);
        CHECK(m.size() == 1 && std::abs(m[0].t - 10.3) < 1e-9 && std::abs(m[0].value - 5) < 1e-9,
              "find_minima locates a parabola minimum between samples");
    }

    // 9. Hohmann transfer. Same orbit -> half a period and no lead angle.
    //    Earth (1 AU) -> Mars: about 259 days and 44.3 deg (H. D. Curtis, Orbital Mechanics, Mars mission example)
    {
        Hohmann same = hohmann(1.0, 1.0, GM_SUN);
        CHECK(std::abs(same.trip_days - phys::PI / std::sqrt(GM_SUN)) < 1e-9 && std::abs(same.lead_deg) < 1e-9,
              "Hohmann to the same orbit: half a period, lead 0 deg");
        Hohmann em = hohmann(1.0, phys::MARS_A_J2000_AU, GM_SUN);
        std::printf("       Earth -> Mars Hohmann: %.1f days, lead %.2f deg\n", em.trip_days, em.lead_deg);
        CHECK(std::abs(em.trip_days - 259) < 1 && std::abs(em.lead_deg - 44.3) < 0.1,
              "Hohmann Earth -> Mars: 259 days, 44.3 deg (textbook)");
    }

    // 10. Text input: dates and method names
    {
        CHECK(jd_to_string(parse_date("2020-07-30")) == "2020-07-30 00:00", "date -> JD -> date round trip");
        CHECK(std::isnan(parse_date("2020-13-01")) && std::isnan(parse_date("tomorrow")), "bad dates are rejected");
        bool all = true;
        for (Method m : ALL_METHODS) {
            Method back;
            all = all && parse_method(method_name(m), back) && back == m;
        }
        Method dummy;
        CHECK(all && !parse_method("Leapfrog", dummy), "method names parse back, unknown names are rejected");
    }

    // 11. N-body (all planets, JPL start state): momentum is exactly conserved by the pairwise forces,
    //     energy only up to the RK4 error. One year, dt = 0.25 day.
    {
        std::vector<std::string> names;
        for (const auto& b : body_catalog()) names.push_back(b.name);
        SolarSystem sys(names);
        double E0 = sys.total_energy();
        Eigen::Vector3d p0 = sys.momentum();
        sys.advance(Method::RK4, 0.25, 365);
        double dE = std::abs((sys.total_energy() - E0) / E0);
        // barycentric frame: total momentum is ~0, so compare with Jupiter's own momentum (the largest term)
        const double JUPITER_A_AU = 5.2026, JUPITER_PERIOD_DAY = 4332.589;          // NASA Jupiter Fact Sheet
        double p_jup = body_catalog()[2].gm * 2 * phys::PI * JUPITER_A_AU / JUPITER_PERIOD_DAY;   // gm * speed
        double dp = (sys.momentum() - p0).norm() / p_jup;
        std::printf("       n-body 1 year: |dE/E| = %.2e, |dp| / p_Jupiter = %.2e (|p0| / p_Jupiter = %.1e)\n", dE,
                    dp, p0.norm() / p_jup);
        CHECK(dE < 1e-10, "n-body RK4 conserves energy (1 year, 9 bodies)");
        CHECK(dp < 1e-12, "n-body conserves total momentum (Newton's third law)");
    }

    std::printf("\n%s (%d failed)\n", g_fail ? "SOME TESTS FAILED" : "ALL TESTS PASSED", g_fail);
    return g_fail ? 1 : 0;
}
