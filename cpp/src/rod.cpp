#include "cosserat/rod.hpp"

namespace cosserat {
namespace {

// state: u (3), r (3), R (9), Gamma (9), chi (9)
constexpr int S = 33;
using State = std::array<double, S>;

inline Mat3 matmul(const double* A, const double* B) {
    Mat3 C{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
    return C;
}

// [a]x B
inline Mat3 skew_mul(const double* a, const double* B) {
    const Mat3 Ah = {0, -a[2], a[1], a[2], 0, -a[0], -a[1], a[0], 0};
    return matmul(Ah.data(), B);
}

void rhs(const State& y, State& dy, const double K[3], const Vec3& us, const Vec3& F) {
    const double* u = y.data();
    const double* R = y.data() + 6;
    const double* Gm = y.data() + 15;
    const double* chi = y.data() + 24;
    // f = R^T F
    const Vec3 f = {R[0] * F[0] + R[3] * F[1] + R[6] * F[2], R[1] * F[0] + R[4] * F[1] + R[7] * F[2],
                    R[2] * F[0] + R[5] * F[1] + R[8] * F[2]};
    const Vec3 m = {K[0] * (u[0] - us[0]), K[1] * (u[1] - us[1]), K[2] * (u[2] - us[2])};  // K (u - u*)
    // (1c): u' = -K^-1 ( [u]x K (u - u*) + [e3]x R^T F ),  [e3]x f = (-f_y, f_x, 0)
    dy[0] = -((u[1] * m[2] - u[2] * m[1]) - f[1]) / K[0];
    dy[1] = -((u[2] * m[0] - u[0] * m[2]) + f[0]) / K[1];
    dy[2] = -(u[0] * m[1] - u[1] * m[0]) / K[2];
    // (1a), (1b)
    dy[3] = R[2], dy[4] = R[5], dy[5] = R[8];
    for (int a = 0; a < 3; ++a) {
        const double r0 = R[3 * a], r1 = R[3 * a + 1], r2 = R[3 * a + 2];
        dy[6 + 3 * a + 0] = r1 * u[2] - r2 * u[1];
        dy[6 + 3 * a + 1] = r2 * u[0] - r0 * u[2];
        dy[6 + 3 * a + 2] = r0 * u[1] - r1 * u[0];
    }
    // (5): Gamma' = K^-1 ( [K(u - u*)]x Gamma - [u]x K Gamma - [e3]x chi )
    Mat3 KG;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) KG[3 * i + j] = K[i] * Gm[3 * i + j];
    const Mat3 A = skew_mul(m.data(), Gm);
    const Mat3 B = skew_mul(u, KG.data());
    for (int j = 0; j < 3; ++j) {
        const double e0 = -chi[3 + j], e1 = chi[j];  // rows of [e3]x chi
        dy[15 + j] = (A[j] - B[j] - e0) / K[0];
        dy[18 + j] = (A[3 + j] - B[3 + j] - e1) / K[1];
        dy[21 + j] = (A[6 + j] - B[6 + j]) / K[2];
    }
    // (7): chi' = [R^T F]x Gamma - [u]x chi
    const Mat3 C1 = skew_mul(f.data(), Gm);
    const Mat3 C2 = skew_mul(u, chi);
    for (int k = 0; k < 9; ++k) dy[24 + k] = C1[k] - C2[k];
}

}  // namespace

Solution integrate(const Rod& rod, const Joints& q, const Vec3& u0, const Vec3& F, int steps, bool with_backbone) {
    const double K[3] = {rod.EI(), rod.EI(), rod.GJ()};
    const double L = rod.length + q.beta;
    State y{};
    y[0] = u0[0], y[1] = u0[1], y[2] = u0[2];
    const double c = std::cos(q.theta), s = std::sin(q.theta);  // (9b): R(0) = Rz(theta)
    const Mat3 R0 = {c, -s, 0, s, c, 0, 0, 0, 1};
    for (int k = 0; k < 9; ++k) y[6 + k] = R0[k];
    y[15] = y[19] = y[23] = 1.0;  // (9c): Gamma(0) = I;  (9d): chi(0) = 0

    Solution out;
    if (with_backbone) out.backbone.push_back({0, 0, 0});
    const double h = L / steps;
    State k1, k2, k3, k4, t;
    for (int n = 0; n < steps; ++n) {
        rhs(y, k1, K, rod.ustar, F);
        for (int i = 0; i < S; ++i) t[i] = y[i] + 0.5 * h * k1[i];
        rhs(t, k2, K, rod.ustar, F);
        for (int i = 0; i < S; ++i) t[i] = y[i] + 0.5 * h * k2[i];
        rhs(t, k3, K, rod.ustar, F);
        for (int i = 0; i < S; ++i) t[i] = y[i] + h * k3[i];
        rhs(t, k4, K, rod.ustar, F);
        for (int i = 0; i < S; ++i) y[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        if (with_backbone) out.backbone.push_back({y[3], y[4], y[5]});
    }
    out.u_end = {y[0], y[1], y[2]};
    out.tip = {y[3], y[4], y[5]};
    for (int k = 0; k < 9; ++k) out.Gamma[k] = y[15 + k];
    return out;
}

}  // namespace cosserat
