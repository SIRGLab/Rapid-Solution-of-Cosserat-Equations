// Unit tests: sensitivities (5), (7) against finite differences, shooting methods and observer.
#include <cstdio>

#include "cosserat/solvers.hpp"

using namespace cosserat;

static int failures = 0;
#define CHECK(cond, ...)                                    \
    do {                                                    \
        if (!(cond)) {                                      \
            std::printf("FAIL %s:%d: ", __FILE__, __LINE__); \
            std::printf(__VA_ARGS__);                       \
            std::printf("\n");                              \
            ++failures;                                     \
        }                                                   \
    } while (0)

int main() {
    Rod rod;
    const Joints q{-0.15, 0.7};
    const Vec3 F = {0.6, -0.8, 0.4};

    // Gamma(l + beta) = d u(l + beta) / d u(0) against central differences
    const Vec3 u0 = {10.0, 3.0, 0.5};
    const Solution s = integrate(rod, q, u0, F, 200);
    double worst = 0;
    for (int k = 0; k < 3; ++k) {
        Vec3 up = u0, um = u0;
        up[k] += 1e-6, um[k] -= 1e-6;
        const Solution sp = integrate(rod, q, up, F, 200), sm = integrate(rod, q, um, F, 200);
        for (int i = 0; i < 3; ++i)
            worst = std::max(worst, std::abs((sp.u_end[i] - sm.u_end[i]) / 2e-6 - s.Gamma[3 * i + k]));
    }
    std::printf("Gamma vs finite differences: %.2e\n", worst);
    CHECK(worst < 1e-6, "Gamma mismatch %g", worst);

    // shooting methods reach the boundary condition (2c)
    Vec3 un = {0, 0, 0}, ub = {14, 5, 0}, um = {14, 5, 0};
    const auto rn = shoot_newton(rod, q, F, un);
    const auto rb = shoot_bfgs(rod, q, F, ub);
    const auto rm = shoot_nelder_mead(rod, q, F, um);
    const double en = norm(residual(rod, integrate(rod, q, un, F)));
    const double eb = norm(residual(rod, integrate(rod, q, ub, F)));
    const double em = norm(residual(rod, integrate(rod, q, um, F)));
    std::printf("Newton |eps| %.1e (%d integrations), BFGS %.1e (%d), Nelder-Mead %.1e (%d)\n", en,
                rn.integrations, eb, rb.integrations, em, rm.integrations);
    CHECK(rn.converged && en < 1e-9, "newton");
    CHECK(eb < 0.05 && em < 0.05, "bfgs / nelder-mead");

    // observer converges to the shooting solution at a fixed configuration
    Observer obs(rod);
    Solution so;
    for (int k = 0; k < 400; ++k) so = obs.step(q, F);
    so = integrate(rod, q, obs.u0(), F);
    const Solution sr = integrate(rod, q, un, F);
    const double tip = norm({so.tip[0] - sr.tip[0], so.tip[1] - sr.tip[1], so.tip[2] - sr.tip[2]});
    std::printf("observer after 2 s: |eps| %.1e, tip error %.2e m\n", norm(residual(rod, so)), tip);
    CHECK(tip < 1e-6, "observer tip error %g", tip);

    std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
    return failures ? 1 : 0;
}
