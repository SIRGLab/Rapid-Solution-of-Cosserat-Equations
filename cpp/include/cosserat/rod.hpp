// Cosserat rod model (eqs. 1-2) in the observable form of eqs. (8)-(9).
//
// The rod is integrated from its base as an initial-value problem in the unknown initial curvature
// u(0). Along with the shape, the sensitivities
//   Gamma(s) = d u(s) / d u(0)            (3a)
//   chi(s)   = d (R^T(s) F) / d u(0)      (3b)
// are integrated with eqs. (5) and (7), starting from Gamma(0) = I and chi(0) = 0.
#pragma once

#include <array>
#include <cmath>
#include <vector>

namespace cosserat {

using Vec3 = std::array<double, 3>;
using Mat3 = std::array<double, 9>;  // row-major

constexpr double kPi = 3.14159265358979323846;

struct Rod {
    double length = 0.400;           // l [m]
    double outer_diameter = 3.0e-3;  // [m]
    double inner_diameter = 2.0e-3;  // [m]
    double E = 70e9;                 // Young's modulus [Pa]
    double G = 10e9;                 // shear modulus [Pa]
    Vec3 ustar = {14.0, 5.0, 0.0};   // precurvature u* [1/m]

    double I() const {
        const double ro = 0.5 * outer_diameter, ri = 0.5 * inner_diameter;
        return kPi / 4.0 * (ro * ro * ro * ro - ri * ri * ri * ri);
    }
    double J() const { return 2.0 * I(); }
    double EI() const { return E * I(); }
    double GJ() const { return G * J(); }
};

// Joint values: translation beta and rotation theta of the rod's base (Fig. 1).
// The rod occupies s in [0, l + beta].
struct Joints {
    double beta = 0.0;
    double theta = 0.0;
};

struct Solution {
    Vec3 tip{};      // r(l + beta)
    Vec3 u_end{};    // u(l + beta)
    Mat3 Gamma{};    // Gamma(l + beta)
    std::vector<Vec3> backbone;
};

// Integrate eqs. (8a)-(8d) with boundary values (9) by RK4 with `steps` steps.
// `F` is the tip force in the global frame. Backbone points are stored if `with_backbone`.
Solution integrate(const Rod& rod, const Joints& q, const Vec3& u0, const Vec3& F, int steps = 100,
                   bool with_backbone = false);

// Boundary condition residual (2c): u(l + beta) - u*.
inline Vec3 residual(const Rod& rod, const Solution& s) {
    return {s.u_end[0] - rod.ustar[0], s.u_end[1] - rod.ustar[1], s.u_end[2] - rod.ustar[2]};
}

inline double norm(const Vec3& v) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); }

}  // namespace cosserat
