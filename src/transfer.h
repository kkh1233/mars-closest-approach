#pragma once
// Hohmann transfer between two circular, coplanar orbits (H. D. Curtis, Orbital Mechanics, ch. 6).
// The spacecraft flies half of the ellipse that touches both orbits; the target planet must be ahead
// at launch by the angle it does NOT cover during the trip, so that both arrive at the same point.
#include <cmath>
#include "constants.h"

struct Hohmann {
    double trip_days;   // flight time = half the period of the transfer ellipse
    double lead_deg;    // required angle of the target ahead of the departure planet at launch
};

inline Hohmann hohmann(double r1_au, double r2_au, double mu) {
    double a = (r1_au + r2_au) / 2;                                        // transfer ellipse
    double trip = phys::PI * std::sqrt(a * a * a / mu);
    double n2 = std::sqrt(mu / (r2_au * r2_au * r2_au));                   // target's angular speed
    return {trip, (phys::PI - n2 * trip) * phys::DEG};
}
