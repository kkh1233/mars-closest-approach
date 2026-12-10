#include "solar_system.h"
#include <cmath>
#include <stdexcept>
#include "constants.h"
#include "data_io.h"

const std::vector<BodyInfo>& body_catalog() {
    using namespace phys;
    static const std::vector<BodyInfo> list = {
        {"Sun", GM_SUN_KM3S2 * KM3S2_TO_AU3D2},         {"Mars", GM_MARS_KM3S2 * KM3S2_TO_AU3D2},
        {"Jupiter", GM_JUPITER_KM3S2 * KM3S2_TO_AU3D2}, {"Saturn", GM_SATURN_KM3S2 * KM3S2_TO_AU3D2},
        {"EarthMoon", GM_EARTHMOON_KM3S2 * KM3S2_TO_AU3D2}, {"Venus", GM_VENUS_KM3S2 * KM3S2_TO_AU3D2},
        {"Mercury", GM_MERCURY_KM3S2 * KM3S2_TO_AU3D2}, {"Uranus", GM_URANUS_KM3S2 * KM3S2_TO_AU3D2},
        {"Neptune", GM_NEPTUNE_KM3S2 * KM3S2_TO_AU3D2}};
    return list;
}

SolarSystem::SolarSystem(const std::vector<std::string>& names) : names_(names) {
    for (const auto& name : names) {
        const BodyInfo* info = nullptr;
        for (const auto& b : body_catalog())
            if (b.name == name) info = &b;
        if (!info) throw std::runtime_error("unknown body: " + name);
        Ephemeris e = read_ephemeris(data_path("init_bary_" + name + ".csv"));
        state_.r.push_back(e.r[0]);
        state_.v.push_back(e.v[0]);
        gravity_.gm.push_back(info->gm);
    }
}

int SolarSystem::index(const std::string& name) const {
    for (size_t i = 0; i < names_.size(); ++i)
        if (names_[i] == name) return static_cast<int>(i);
    return -1;
}

const Vec3<double>& SolarSystem::position(const std::string& name) const {
    int i = index(name);
    if (i < 0) throw std::runtime_error("body not loaded: " + name);
    return state_.r[i];
}

double SolarSystem::total_energy() const {
    double e = 0;
    const auto& r = state_.r;
    const auto& gm = gravity_.gm;
    // E / G: sum over i of (gm_i v_i^2 / 2) - sum over pairs of gm_i gm_j / r_ij  (all scaled by 1/G)
    for (size_t i = 0; i < r.size(); ++i) {
        e += 0.5 * gm[i] * state_.v[i].squaredNorm();
        for (size_t j = i + 1; j < r.size(); ++j) e -= gm[i] * gm[j] / (r[j] - r[i]).norm();
    }
    return e;
}

Vec3<double> SolarSystem::momentum() const {
    Vec3<double> p = Vec3<double>::Zero();
    for (size_t i = 0; i < state_.v.size(); ++i) p += gravity_.gm[i] * state_.v[i];
    return p;
}

void SolarSystem::advance(Method m, double dt, double days) {
    long steps = std::lround(days / dt);
    for (long k = 0; k < steps; ++k) step(m, state_, dt, gravity_);
    t_ += steps * dt;
}
