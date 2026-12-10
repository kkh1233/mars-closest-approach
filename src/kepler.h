#pragma once
// Exact (analytic) two-body solution: the "correct answer" for the integrator experiments.
// Propagates an elliptic orbit by solving Kepler's equation M = E - e sin E with Newton's method,
// then uses the Lagrange f and g coefficients: r(t) = f r0 + g v0.
#include <Eigen/Dense>

struct KeplerOrbit {
    Eigen::Vector3d r0, v0;   // state at t = 0
    double mu;                // G (M + m)
    double a, e, n;           // semi-major axis, eccentricity, mean motion
    double E0;                // eccentric anomaly at t = 0

    KeplerOrbit(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu_);

    // position and velocity after time t
    void propagate(double t, Eigen::Vector3d& r, Eigen::Vector3d& v) const;

    double period() const;
};

// Solve M = E - e sin E for E (Newton iteration, converges to machine precision for e < 1)
double solve_kepler(double M, double e);

// Specific orbital energy and angular momentum (conserved quantities)
double orbital_energy(const Eigen::Vector3d& r, const Eigen::Vector3d& v, double mu);
Eigen::Vector3d angular_momentum(const Eigen::Vector3d& r, const Eigen::Vector3d& v);
