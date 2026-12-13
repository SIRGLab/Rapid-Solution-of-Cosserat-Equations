#include "cosserat/solvers.hpp"

#include <algorithm>

namespace cosserat {
namespace {

Mat3 mul(const Mat3& A, const Mat3& B) {
    Mat3 C{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) C[3 * i + j] += A[3 * i + k] * B[3 * k + j];
    return C;
}
Mat3 transpose(const Mat3& A) {
    return {A[0], A[3], A[6], A[1], A[4], A[7], A[2], A[5], A[8]};
}
Vec3 mul(const Mat3& A, const Vec3& x) {
    return {A[0] * x[0] + A[1] * x[1] + A[2] * x[2], A[3] * x[0] + A[4] * x[1] + A[5] * x[2],
            A[6] * x[0] + A[7] * x[1] + A[8] * x[2]};
}
bool inverse(const Mat3& A, Mat3& Ai) {
    const double c00 = A[4] * A[8] - A[5] * A[7], c01 = A[5] * A[6] - A[3] * A[8], c02 = A[3] * A[7] - A[4] * A[6];
    const double det = A[0] * c00 + A[1] * c01 + A[2] * c02;
    if (std::abs(det) < 1e-300) return false;
    const double id = 1.0 / det;
    Ai = {c00 * id, (A[2] * A[7] - A[1] * A[8]) * id, (A[1] * A[5] - A[2] * A[4]) * id,
          c01 * id, (A[0] * A[8] - A[2] * A[6]) * id, (A[2] * A[3] - A[0] * A[5]) * id,
          c02 * id, (A[1] * A[6] - A[0] * A[7]) * id, (A[0] * A[4] - A[1] * A[3]) * id};
    return true;
}
double dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

}  // namespace

// ------------------------------------------------------------------------------------------------
Observer::Observer(const Rod& rod, const ObserverConfig& cfg) : rod_(rod), cfg_(cfg) {
    P_ = {cfg.P0, 0, 0, 0, cfg.P0, 0, 0, 0, cfg.P0};
}

Solution Observer::step(const Joints& q, const Vec3& F, bool with_backbone) {
    Solution s = integrate(rod_, q, u0_, F, cfg_.steps, with_backbone);
    const Vec3 eps = residual(rod_, s);  // (10)
    const Mat3 Gt = transpose(s.Gamma);
    Mat3 H = mul(Gt, s.Gamma);  // Gamma^T R Gamma
    for (double& v : H) v *= cfg_.R;
    // Riccati (12) in discrete form: measurement update ...
    Mat3 Pinv;
    inverse(P_, Pinv);
    for (int k = 0; k < 9; ++k) Pinv[k] += cfg_.dt * H[k];
    Mat3 Pp;
    inverse(Pinv, Pp);
    // ... observer update (11): du(0)/dt = -P Gamma^T R eps
    Vec3 g = mul(Gt, eps);
    for (double& v : g) v *= cfg_.R;
    const Vec3 d = mul(Pp, g);
    for (int i = 0; i < 3; ++i) u0_[i] -= cfg_.dt * d[i];
    // ... and time update with Q
    P_ = Pp;
    for (int i = 0; i < 3; ++i) P_[4 * i] += cfg_.dt * cfg_.Q;
    return s;
}

// ------------------------------------------------------------------------------------------------
ShootResult shoot_newton(const Rod& rod, const Joints& q, const Vec3& F, Vec3& u0, double tol, int steps) {
    ShootResult res;
    Solution s = integrate(rod, q, u0, F, steps);
    ++res.integrations;
    Vec3 e = residual(rod, s);
    for (int it = 0; it < 50; ++it) {
        if (norm(e) < tol) {
            res.converged = true;
            return res;
        }
        Mat3 Gi;
        if (!inverse(s.Gamma, Gi)) return res;
        const Vec3 d = mul(Gi, e);
        double t = 1.0;
        for (int ls = 0; ls < 20; ++ls, t *= 0.5) {
            const Vec3 ut = {u0[0] - t * d[0], u0[1] - t * d[1], u0[2] - t * d[2]};
            Solution st = integrate(rod, q, ut, F, steps);
            ++res.integrations;
            const Vec3 et = residual(rod, st);
            if (norm(et) < norm(e) || ls == 19) {
                u0 = ut, s = st, e = et;
                break;
            }
        }
        res.iterations = it + 1;
    }
    res.converged = norm(e) < tol;
    return res;
}

ShootResult shoot_bfgs(const Rod& rod, const Joints& q, const Vec3& F, Vec3& u0, double tol, int steps) {
    ShootResult res;
    auto f = [&](const Vec3& u) {
        ++res.integrations;
        const Vec3 e = residual(rod, integrate(rod, q, u, F, steps));
        return 0.5 * dot(e, e);
    };
    auto grad = [&](const Vec3& u, double fu) {  // forward differences, as in common implementations
        Vec3 g;
        for (int i = 0; i < 3; ++i) {
            Vec3 up = u;
            const double h = 1e-7 * std::max(1.0, std::abs(u[i]));
            up[i] += h;
            g[i] = (f(up) - fu) / h;
        }
        return g;
    };
    Mat3 Hi = {1, 0, 0, 0, 1, 0, 0, 0, 1};  // inverse Hessian estimate
    double fx = f(u0);
    Vec3 g = grad(u0, fx);
    for (int it = 0; it < 200; ++it) {
        if (std::max({std::abs(g[0]), std::abs(g[1]), std::abs(g[2])}) < tol) {
            res.converged = true;
            break;
        }
        Vec3 p = mul(Hi, g);
        for (double& v : p) v = -v;
        if (dot(p, g) >= 0) {  // reset to steepest descent
            Hi = {1, 0, 0, 0, 1, 0, 0, 0, 1};
            p = {-g[0], -g[1], -g[2]};
        }
        double t = 1.0, ft = 0;
        Vec3 ut;
        for (int ls = 0; ls < 30; ++ls, t *= 0.5) {  // Armijo backtracking
            ut = {u0[0] + t * p[0], u0[1] + t * p[1], u0[2] + t * p[2]};
            ft = f(ut);
            if (ft <= fx + 1e-4 * t * dot(g, p)) break;
        }
        const Vec3 gt = grad(ut, ft);
        const Vec3 sv = {ut[0] - u0[0], ut[1] - u0[1], ut[2] - u0[2]};
        const Vec3 yv = {gt[0] - g[0], gt[1] - g[1], gt[2] - g[2]};
        const double sy = dot(sv, yv);
        if (sy > 1e-12) {  // BFGS update of the inverse Hessian
            const Vec3 Hy = mul(Hi, yv);
            const double yHy = dot(yv, Hy);
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    Hi[3 * i + j] += (sy + yHy) * sv[i] * sv[j] / (sy * sy) - (Hy[i] * sv[j] + sv[i] * Hy[j]) / sy;
        }
        u0 = ut, fx = ft, g = gt;
        res.iterations = it + 1;
    }
    return res;
}

ShootResult shoot_nelder_mead(const Rod& rod, const Joints& q, const Vec3& F, Vec3& u0, double tol, int steps) {
    ShootResult res;
    auto f = [&](const Vec3& u) {
        ++res.integrations;
        return norm(residual(rod, integrate(rod, q, u, F, steps)));
    };
    std::array<Vec3, 4> x;
    std::array<double, 4> fv;
    x[0] = u0;
    for (int i = 0; i < 3; ++i) {  // initial simplex: 5 % (or 0.025) steps, as in common implementations
        x[i + 1] = u0;
        x[i + 1][i] += u0[i] != 0.0 ? 0.05 * u0[i] : 0.025;
    }
    for (int i = 0; i < 4; ++i) fv[i] = f(x[i]);
    for (int it = 0; it < 2000; ++it) {
        std::array<int, 4> o = {0, 1, 2, 3};
        std::sort(o.begin(), o.end(), [&](int a, int b) { return fv[a] < fv[b]; });
        std::array<Vec3, 4> xs;
        std::array<double, 4> fs;
        for (int i = 0; i < 4; ++i) xs[i] = x[o[i]], fs[i] = fv[o[i]];
        x = xs, fv = fs;
        double size = 0;
        for (int i = 1; i < 4; ++i)
            for (int k = 0; k < 3; ++k) size = std::max(size, std::abs(x[i][k] - x[0][k]));
        res.iterations = it;
        if (fv[3] - fv[0] <= tol && size <= tol) {
            res.converged = true;
            break;
        }
        Vec3 c{};
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 3; ++k) c[k] += x[i][k] / 3.0;
        auto along = [&](double a) {
            return Vec3{c[0] + a * (x[3][0] - c[0]), c[1] + a * (x[3][1] - c[1]), c[2] + a * (x[3][2] - c[2])};
        };
        const Vec3 xr = along(-1.0);
        const double fr = f(xr);
        if (fr < fv[0]) {
            const Vec3 xe = along(-2.0);
            const double fe = f(xe);
            if (fe < fr) x[3] = xe, fv[3] = fe;
            else x[3] = xr, fv[3] = fr;
        } else if (fr < fv[2]) {
            x[3] = xr, fv[3] = fr;
        } else {
            const Vec3 xc = fr < fv[3] ? along(-0.5) : along(0.5);
            const double fc = f(xc);
            if (fc < std::min(fr, fv[3])) {
                x[3] = xc, fv[3] = fc;
            } else {  // shrink
                for (int i = 1; i < 4; ++i) {
                    for (int k = 0; k < 3; ++k) x[i][k] = x[0][k] + 0.5 * (x[i][k] - x[0][k]);
                    fv[i] = f(x[i]);
                }
            }
        }
    }
    u0 = x[0];
    return res;
}

}  // namespace cosserat
