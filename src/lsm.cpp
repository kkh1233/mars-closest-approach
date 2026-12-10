#include "lsm.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

const char* solver_name(Solver s) {
    switch (s) {
        case Solver::NormalEquation: return "NormalEquation";
        case Solver::QR: return "QR";
        default: return "SVD";
    }
}

Eigen::VectorXd least_squares(const Eigen::MatrixXd& X, const Eigen::VectorXd& y, Solver s) {
    switch (s) {
        case Solver::NormalEquation:
            return (X.transpose() * X).inverse() * X.transpose() * y;   // same form as the lecture
        case Solver::QR:
            return X.colPivHouseholderQr().solve(y);
        default:
            return X.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(y);
    }
}

double condition_number(const Eigen::MatrixXd& M) {
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(M);
    const auto& sv = svd.singularValues();
    return sv(0) / sv(sv.size() - 1);
}

Eigen::VectorXd polyfit(const std::vector<double>& x, const std::vector<double>& y, int degree, Solver s) {
    Eigen::MatrixXd X(x.size(), degree + 1);
    Eigen::VectorXd Y(y.size());
    for (size_t i = 0; i < x.size(); ++i) {
        for (int k = 0; k <= degree; ++k) X(i, k) = std::pow(x[i], k);
        Y(i) = y[i];
    }
    return least_squares(X, Y, s);
}

Eigen::Vector3d fit_plane_normal(const std::vector<Eigen::Vector3d>& pts) {
    Eigen::MatrixXd P(pts.size(), 3);
    for (size_t i = 0; i < pts.size(); ++i) P.row(i) = pts[i].transpose();
    Eigen::JacobiSVD<Eigen::MatrixXd> svd(P, Eigen::ComputeThinV);
    Eigen::Vector3d n = svd.matrixV().col(2);       // smallest singular value
    if (n.z() < 0) n = -n;                          // point "up" (prograde orbit)
    return n.normalized();
}

void plane_basis(const Eigen::Vector3d& n, Eigen::Vector3d& u, Eigen::Vector3d& w) {
    u = Eigen::Vector3d::UnitZ().cross(n);          // line of nodes (plane meets the ecliptic)
    if (u.norm() < 1e-12) u = Eigen::Vector3d::UnitX();
    u.normalize();
    w = n.cross(u).normalized();
}

EllipseFit fit_conic(const std::vector<double>& x, const std::vector<double>& y, Solver s) {
    if (x.size() < 5) throw std::runtime_error("fit_conic needs at least 5 points");
    Eigen::MatrixXd X(x.size(), 5);
    Eigen::VectorXd one = Eigen::VectorXd::Ones(x.size());
    for (size_t i = 0; i < x.size(); ++i)
        X.row(i) << x[i] * x[i], x[i] * y[i], y[i] * y[i], x[i], y[i];
    Eigen::VectorXd c = least_squares(X, one, s);

    EllipseFit f{};
    f.A = c(0); f.B = c(1); f.C = c(2); f.D = c(3); f.E = c(4);
    f.cond = condition_number(X);
    f.rms_residual = std::sqrt((X * c - one).squaredNorm() / x.size());

    // centre: gradient of the conic is zero -> [2A B; B 2C] [cx cy]^T = -[D E]^T
    Eigen::Matrix2d H;
    H << 2 * f.A, f.B, f.B, 2 * f.C;
    Eigen::Vector2d ctr = H.inverse() * Eigen::Vector2d(-f.D, -f.E);
    f.cx = ctr(0); f.cy = ctr(1);
    // value of the conic (minus 1) at the centre, then axes from the eigenvalues of the quadratic form
    double F0 = f.A * f.cx * f.cx + f.B * f.cx * f.cy + f.C * f.cy * f.cy + f.D * f.cx + f.E * f.cy - 1;
    Eigen::Matrix2d Q;
    Q << f.A, f.B / 2, f.B / 2, f.C;
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> es(Q);
    // semi-axes: -F0 / lambda_i. The overall sign of the conic can flip with noisy data
    // (both eigenvalues negative, F0 > 0); it is still an ellipse, so take the larger axis as a.
    // If -F0 / lambda_i < 0 for an axis the fit is not an ellipse (hyperbola) and a, b become NaN.
    double ax1 = std::sqrt(-F0 / es.eigenvalues()(0)), ax2 = std::sqrt(-F0 / es.eigenvalues()(1));
    int major_col = (ax1 >= ax2) ? 0 : 1;
    f.a = std::max(ax1, ax2);
    f.b = std::min(ax1, ax2);
    f.e = std::sqrt(1 - (f.b * f.b) / (f.a * f.a));
    Eigen::Vector2d major = es.eigenvectors().col(major_col);
    f.angle = std::atan2(major(1), major(0));
    f.focus_offset = ctr.norm();
    return f;
}
