#pragma once
// Physical constants used everywhere. Units in this project: length = AU, time = day.

namespace phys {

constexpr double PI = 3.14159265358979323846;
constexpr double DEG = 180.0 / PI;                 // radians -> degrees

// IAU 2012 Resolution B2: 1 au = 149 597 870 700 m (exact by definition)
constexpr double AU_KM = 149597870.700;
constexpr double DAY_S = 86400.0;

// GM values in km^3/s^2 from JPL planetary ephemeris DE440
// (R. S. Park et al., "The JPL Planetary and Lunar Ephemerides DE440 and DE441", AJ 161:105, 2021).
// Planets with moons use the system value (planet + moons), matching the Horizons system barycenters.
constexpr double GM_SUN_KM3S2 = 132712440041.279419;
constexpr double GM_MERCURY_KM3S2 = 22031.868551;
constexpr double GM_VENUS_KM3S2 = 324858.592000;
constexpr double GM_EARTHMOON_KM3S2 = 403503.235502;
constexpr double GM_MARS_KM3S2 = 42828.375214;
constexpr double GM_JUPITER_KM3S2 = 126712764.100000;
constexpr double GM_SATURN_KM3S2 = 37940584.841800;
constexpr double GM_URANUS_KM3S2 = 5794556.400000;
constexpr double GM_NEPTUNE_KM3S2 = 6836527.100580;

// km^3/s^2 -> AU^3/day^2
constexpr double KM3S2_TO_AU3D2 = DAY_S * DAY_S / (AU_KM * AU_KM * AU_KM);

constexpr double GM_SUN = GM_SUN_KM3S2 * KM3S2_TO_AU3D2;   // ~2.959122e-4 AU^3/day^2 (= k^2, Gaussian constant)
constexpr double GM_MARS = GM_MARS_KM3S2 * KM3S2_TO_AU3D2;

// NASA Mars Fact Sheet, mean orbital elements (J2000), https://nssdc.gsfc.nasa.gov/planetary/factsheet/marsfact.html
constexpr double MARS_A_J2000_AU = 1.52366231;
constexpr double MARS_E_J2000 = 0.09341233;

// Julian date of the first data row (2016-01-01 00:00 TDB)
constexpr double JD_START = 2457388.5;

}  // namespace phys
