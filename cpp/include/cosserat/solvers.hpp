// Nonlinear partial observer (Section III) and the shooting methods it is compared with (Section IV).
#pragma once

#include "cosserat/rod.hpp"

namespace cosserat {

// Observer of eqs. (10)-(12). Per sample it integrates the rod once and updates
//   eps   = u(l + beta) - u*                                   (10)
//   du0   = -P Gamma^T R eps                                    (11)
//   dP    = -P Gamma^T R Gamma P + Q                            (12)
// with Q = q I and R = r I. P is advanced in its discrete form P+ = (P^-1 + dt Gamma^T R Gamma)^-1 + dt Q.
struct ObserverConfig {
    double Q = 30.0;
    double R = 120.0;
    double P0 = 1.0;
    double dt = 0.005;  // 200 Hz
    int steps = 100;    // RK4 steps along the rod
};

class Observer {
public:
    Observer(const Rod& rod, const ObserverConfig& cfg = {});
    // One sample: returns the rod solution for the current estimate, then updates u(0).
    Solution step(const Joints& q, const Vec3& F, bool with_backbone = false);
    const Vec3& u0() const { return u0_; }
    void set_u0(const Vec3& u) { u0_ = u; }

private:
    Rod rod_;
    ObserverConfig cfg_;
    Vec3 u0_{};
    Mat3 P_{};
};

// Shooting methods: find u(0) such that u(l + beta) = u*. `u0` is the warm start and the result.
struct ShootResult {
    bool converged = false;
    int iterations = 0;
    int integrations = 0;  // rod integrations used
};

// Newton's method with the exact Jacobian Gamma(l + beta): used as the reference solution.
ShootResult shoot_newton(const Rod& rod, const Joints& q, const Vec3& F, Vec3& u0, double tol = 1e-10,
                         int steps = 100);
// Quasi-Newton (BFGS) on 0.5 |u(l + beta) - u*|^2 with finite-difference gradients.
ShootResult shoot_bfgs(const Rod& rod, const Joints& q, const Vec3& F, Vec3& u0, double tol = 1e-3,
                       int steps = 100);
// Nelder-Mead simplex on |u(l + beta) - u*|.
ShootResult shoot_nelder_mead(const Rod& rod, const Joints& q, const Vec3& F, Vec3& u0, double tol = 1e-3,
                              int steps = 100);

}  // namespace cosserat
