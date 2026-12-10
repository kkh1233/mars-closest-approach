#pragma once
// Numerical integrators for r'' = a(r) (lecture 3: integration as a sum, midpoint dt/2 idea).
// All methods share one interface: step(method, state, dt, accel).
// The scalar type T is a template parameter so the same code runs in float and double.
#include <Eigen/Dense>
#include <string>
#include <vector>

template <typename T>
using Vec3 = Eigen::Matrix<T, 3, 1>;

template <typename T>
using Vec3List = std::vector<Vec3<T>>;

template <typename T>
struct State {
    Vec3List<T> r, v;    // position and velocity of every body
    Vec3List<T> a;       // cached acceleration (used by Velocity Verlet)
    bool a_valid = false;
};

enum class Method { Euler, RK2, RK4, Verlet };
constexpr Method ALL_METHODS[] = {Method::Euler, Method::RK2, Method::RK4, Method::Verlet};

inline const char* method_name(Method m) {
    switch (m) {
        case Method::Euler: return "Euler";
        case Method::RK2: return "RK2";
        case Method::RK4: return "RK4";
        default: return "Verlet";
    }
}

// "RK4" -> Method::RK4; false if the name is unknown
inline bool parse_method(const std::string& s, Method& m) {
    for (Method c : ALL_METHODS)
        if (s == method_name(c)) { m = c; return true; }
    return false;
}

// Theoretical order of the global error: error ~ dt^p
inline int method_order(Method m) {
    switch (m) {
        case Method::Euler: return 1;
        case Method::RK4: return 4;
        default: return 2;
    }
}

// Acceleration evaluations per step (cost); Verlet reuses the cached value from the previous step.
inline int evals_per_step(Method m) {
    switch (m) {
        case Method::Euler: return 1;
        case Method::RK2: return 2;
        case Method::RK4: return 4;
        default: return 1;
    }
}

namespace detail {
template <typename T>
Vec3List<T> axpy(const Vec3List<T>& x, const Vec3List<T>& y, T s) {   // x + s*y
    Vec3List<T> out(x.size());
    for (size_t i = 0; i < x.size(); ++i) out[i] = x[i] + s * y[i];
    return out;
}
}  // namespace detail

// Accel is any callable: void accel(const Vec3List<T>& r, Vec3List<T>& a)
template <typename T, typename Accel>
void step(Method m, State<T>& s, T dt, const Accel& accel) {
    using detail::axpy;
    const size_t n = s.r.size();
    Vec3List<T> a0(n);
    switch (m) {
        case Method::Euler: {             // rectangle rule: value at the start of the interval
            accel(s.r, a0);
            for (size_t i = 0; i < n; ++i) {
                s.r[i] += dt * s.v[i];
                s.v[i] += dt * a0[i];
            }
            break;
        }
        case Method::RK2: {               // midpoint rule (lecture: v((n - 1/2) dt) dt)
            accel(s.r, a0);
            Vec3List<T> r_mid = axpy(s.r, s.v, dt / 2), v_mid = axpy(s.v, a0, dt / 2), a_mid(n);
            accel(r_mid, a_mid);
            for (size_t i = 0; i < n; ++i) {
                s.r[i] += dt * v_mid[i];
                s.v[i] += dt * a_mid[i];
            }
            break;
        }
        case Method::RK4: {               // classic 4th order Runge-Kutta
            Vec3List<T> k1v(n), k2v(n), k3v(n), k4v(n);
            accel(s.r, k1v);
            const Vec3List<T>& k1r = s.v;
            Vec3List<T> k2r = axpy(s.v, k1v, dt / 2);
            accel(axpy(s.r, k1r, dt / 2), k2v);
            Vec3List<T> k3r = axpy(s.v, k2v, dt / 2);
            accel(axpy(s.r, k2r, dt / 2), k3v);
            Vec3List<T> k4r = axpy(s.v, k3v, dt);
            accel(axpy(s.r, k3r, dt), k4v);
            for (size_t i = 0; i < n; ++i) {
                s.r[i] += dt / 6 * (k1r[i] + 2 * k2r[i] + 2 * k3r[i] + k4r[i]);
                s.v[i] += dt / 6 * (k1v[i] + 2 * k2v[i] + 2 * k3v[i] + k4v[i]);
            }
            break;
        }
        case Method::Verlet: {            // velocity Verlet (symplectic, 2nd order)
            if (!s.a_valid) { s.a.resize(n); accel(s.r, s.a); s.a_valid = true; }
            for (size_t i = 0; i < n; ++i) s.r[i] += dt * s.v[i] + (dt * dt / 2) * s.a[i];
            accel(s.r, a0);
            for (size_t i = 0; i < n; ++i) s.v[i] += (dt / 2) * (s.a[i] + a0[i]);
            s.a = a0;
            break;
        }
    }
    if (m != Method::Verlet) s.a_valid = false;
}

// Central force from a body fixed at the origin: a = -mu r / |r|^3 (two-body problem)
template <typename T>
struct CentralGravity {
    T mu;
    void operator()(const Vec3List<T>& r, Vec3List<T>& a) const {
        for (size_t i = 0; i < r.size(); ++i) {
            T d = r[i].norm();
            a[i] = -mu / (d * d * d) * r[i];
        }
    }
};

// Mutual gravity of all bodies (n-body problem), gm[i] = G * m_i
template <typename T>
struct NBodyGravity {
    std::vector<T> gm;
    void operator()(const Vec3List<T>& r, Vec3List<T>& a) const {
        for (auto& x : a) x.setZero();
        for (size_t i = 0; i < r.size(); ++i)
            for (size_t j = i + 1; j < r.size(); ++j) {
                Vec3<T> d = r[j] - r[i];
                T dist = d.norm();
                Vec3<T> f = d / (dist * dist * dist);
                a[i] += gm[j] * f;
                a[j] -= gm[i] * f;
            }
    }
};
