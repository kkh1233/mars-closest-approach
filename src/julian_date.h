#pragma once
// Calendar date <-> Julian date (J. Meeus, Astronomical Algorithms, 2nd ed., ch. 7).
// Horizons times are TDB; the ~69 s difference from UTC is ignored (far below one day).
#include <cmath>
#include <cstdio>
#include <string>

inline double calendar_to_jd(int year, int month, double day) {
    if (month <= 2) { year -= 1; month += 12; }
    int A = year / 100;
    int B = 2 - A + A / 4;                                    // Gregorian calendar correction
    return std::floor(365.25 * (year + 4716)) + std::floor(30.6001 * (month + 1)) + day + B - 1524.5;
}

// "YYYY-MM-DD" -> Julian date at 00:00. Returns NaN if the text is not a date.
inline double parse_date(const std::string& s) {
    int y, m, d;
    if (std::sscanf(s.c_str(), "%d-%d-%d", &y, &m, &d) != 3 || m < 1 || m > 12 || d < 1 || d > 31) return NAN;
    return calendar_to_jd(y, m, d);
}

// Julian date -> "YYYY-MM-DD HH:MM"
inline std::string jd_to_string(double jd) {
    double z = std::floor(jd + 0.5), f = jd + 0.5 - z;
    double alpha = std::floor((z - 1867216.25) / 36524.25);
    double a = z + 1 + alpha - std::floor(alpha / 4);
    double b = a + 1524, c = std::floor((b - 122.1) / 365.25), d = std::floor(365.25 * c);
    double e = std::floor((b - d) / 30.6001);
    int day = static_cast<int>(b - d - std::floor(30.6001 * e));
    int month = static_cast<int>(e < 14 ? e - 1 : e - 13);
    int year = static_cast<int>(month > 2 ? c - 4716 : c - 4715);
    int minutes = static_cast<int>(std::lround(f * 24 * 60));
    if (minutes == 24 * 60) minutes = 24 * 60 - 1;           // keep the same calendar day when rounding
    char buf[32];
    std::snprintf(buf, sizeof buf, "%04d-%02d-%02d %02d:%02d", year, month, day, minutes / 60, minutes % 60);
    return buf;
}
