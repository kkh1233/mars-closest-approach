#pragma once
// Find the minima of a sampled curve y[0..n-1] (one sample per unit of time).
// Lecture 3 differentiation: the slope is the central difference y'(i) = (y[i+1] - y[i-1]) / 2.
// A minimum is where y' changes sign from - to +; the exact time is found by linear interpolation of y',
// and the value there by a parabola through the three nearest samples.
#include <cmath>
#include <vector>

struct Extremum {
    double t;        // time of the minimum, in sample units (may be fractional)
    double value;    // interpolated minimum value
};

inline std::vector<Extremum> find_minima(const std::vector<double>& y) {
    std::vector<Extremum> out;
    const int n = static_cast<int>(y.size());
    auto slope = [&](int i) { return (y[i + 1] - y[i - 1]) / 2.0; };      // central difference
    for (int i = 1; i + 2 < n; ++i) {
        double s0 = slope(i), s1 = slope(i + 1);
        if (s0 < 0 && s1 >= 0) {
            double t = i + s0 / (s0 - s1);                                   // where the slope is zero
            int c = static_cast<int>(std::lround(t));                       // nearest sample as the parabola centre
            if (c < 1) c = 1;
            if (c > n - 2) c = n - 2;
            double u = t - c;                                                // offset from the centre
            double a = (y[c + 1] - 2 * y[c] + y[c - 1]) / 2, b = (y[c + 1] - y[c - 1]) / 2;
            out.push_back({t, y[c] + b * u + a * u * u});
        }
    }
    return out;
}
