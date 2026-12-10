#pragma once
// Least squares fits (lecture 4: normal equation X^T X a = X^T y), extended to conics and planes.
#include <Eigen/Dense>
#include <vector>

enum class Solver { NormalEquation, QR, SVD };
const char* solver_name(Solver s);

// Solve min |X a - y|^2 with the chosen solver.
// NormalEquation is the lecture method: a = (X^T X)^-1 X^T y.
Eigen::VectorXd least_squares(const Eigen::MatrixXd& X, const Eigen::VectorXd& y, Solver s);

// Condition number of a matrix (ratio of largest to smallest singular value)
double condition_number(const Eigen::MatrixXd& M);

// y = c0 + c1 x + ... + cd x^d (lecture 4 polynomial fit)
Eigen::VectorXd polyfit(const std::vector<double>& x, const std::vector<double>& y, int degree,
                        Solver s = Solver::NormalEquation);

// Plane through the origin (the Sun): minimise sum (n . p)^2 over unit normal n.
// Solution = right singular vector with the smallest singular value (SVD).
Eigen::Vector3d fit_plane_normal(const std::vector<Eigen::Vector3d>& pts);

// Orthonormal basis (u, w) of the plane with normal n; u lies on the ecliptic (ascending node direction)
void plane_basis(const Eigen::Vector3d& n, Eigen::Vector3d& u, Eigen::Vector3d& w);

// Ellipse parameters recovered from a conic fit
struct EllipseFit {
    double A, B, C, D, E;       // A x^2 + B x y + C y^2 + D x + E y = 1
    double a, b, e;             // semi-major, semi-minor axis, eccentricity
    double cx, cy;              // centre
    double angle;               // direction of the major axis (rad)
    double focus_offset;        // |centre - origin| (should equal a*e if the Sun is at a focus)
    double cond;                // condition number of the design matrix X
    double rms_residual;        // RMS of (conic value - 1)
};

EllipseFit fit_conic(const std::vector<double>& x, const std::vector<double>& y, Solver s);
