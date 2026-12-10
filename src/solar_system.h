#pragma once
// The n-body solar system used by Q4, the planner and the simulator.
// Initial states: JPL Horizons barycentric vectors on 2016-01-01 (data/init_bary_<name>.csv).
#include <string>
#include <vector>
#include "integrators.h"

struct BodyInfo {
    std::string name;     // file name part in data/init_bary_<name>.csv
    double gm;            // G * mass [AU^3 / day^2]
};

// Sun and the eight planets (system barycentres), ordered by their pull on Mars
const std::vector<BodyInfo>& body_catalog();

class SolarSystem {
public:
    // Load the named bodies (any subset of body_catalog(), in the given order)
    explicit SolarSystem(const std::vector<std::string>& names);

    int index(const std::string& name) const;            // -1 if not loaded
    const Vec3<double>& position(const std::string& name) const;
    double days() const { return t_; }                   // days since 2016-01-01
    double total_energy() const;                         // kinetic + potential (barycentric)
    Vec3<double> momentum() const;                       // sum of gm_i v_i (scaled by 1/G), constant in theory

    // Integrate forward by `days` with fixed step dt (days must be a whole number of steps)
    void advance(Method m, double dt, double days);

private:
    std::vector<std::string> names_;
    State<double> state_;
    NBodyGravity<double> gravity_;
    double t_ = 0;
};
