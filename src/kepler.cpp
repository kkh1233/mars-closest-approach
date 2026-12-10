#include "kepler.h"
#include <cmath>
#include "constants.h"

double solve_kepler(double M, double e) {
    M = std::remainder(M, 2 * phys::PI);          // keep M in [-pi, pi]
    double E = (e < 0.8) ? M : phys::PI;
    for (int it = 0; it < 50; ++it) {
        double dE = (E - e * std::sin(E) - M) / (1 - e * std::cos(E));
        E -= dE;
        if (std::abs(dE) < 1e-15) break;
    }
    return E;
}

double orbital_energy(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu) {
    return 0.5 * v.squaredNorm() - mu / r.norm();
}

Eigen::Vector3d angular_momentum(const Eigen::Vector3d& r, const Eigen::Vector3d& v) {
    return r.cross(v);
}

KeplerOrbit::KeplerOrbit(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu_)
    : r0(r), v0(v), mu(mu_) {
    double rn = r0.norm();
    a = -mu / (2 * orbital_energy(r0, v0, mu));       // vis-viva: energy = -mu / 2a
    Eigen::Vector3d ev = v0.cross(angular_momentum(r0, v0)) / mu - r0 / rn;   // eccentricity vector
    e = ev.norm();
    n = std::sqrt(mu / (a * a * a));
    double cosE = (1 - rn / a) / e;
    double sinE = r0.dot(v0) / (e * std::sqrt(mu * a));
    E0 = std::atan2(sinE, cosE);
}

double KeplerOrbit::period() const { return 2 * phys::PI / n; }

void KeplerOrbit::propagate(double t, Eigen::Vector3d& r, Eigen::Vector3d& v) const {
    double M0 = E0 - e * std::sin(E0);
    double M = M0 + n * t;                                // mean anomaly, not wrapped (many orbits)
    double Mw = std::remainder(M, 2 * phys::PI);
    double E = solve_kepler(Mw, e) + (M - Mw);            // add back the whole turns
    double dEfull = E - E0;                               // eccentric anomaly swept since t = 0
    double rn0 = r0.norm();
    double f = 1 - a / rn0 * (1 - std::cos(dEfull));
    double g = t - (dEfull - std::sin(dEfull)) / n;
    r = f * r0 + g * v0;
    double rn = r.norm();
    double fdot = -std::sqrt(mu * a) / (rn * rn0) * std::sin(dEfull);
    double gdot = 1 - a / rn * (1 - std::cos(dEfull));
    v = fdot * r0 + gdot * v0;
}
