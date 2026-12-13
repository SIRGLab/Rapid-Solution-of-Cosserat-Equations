// Simulation study of Section IV.
//   1. Table I rod, pushed at 10 mm/s and rotated one turn in 10 s, with the tip force
//      F(t) = [sin(2 pi t/10), cos(2 pi t/10), sin(2 pi t/10)] N, sampled at 200 Hz (Figs. 3-4)
//   2. 20 further runs with different rod dimensions and rotation rates between pi/50 and pi/5 rad/s
//      (Table II)
// Each sample is solved by the observer (one rod integration) and by shooting methods warm-started
// from the previous sample: quasi-Newton (BFGS), Nelder-Mead and Levenberg-Marquardt, all with a
// tolerance of 1e-3. Newton's method with the exact Jacobian and tolerance 1e-10 is the reference.
//
// usage: cosserat_simulate <output directory>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "cosserat/solvers.hpp"

using namespace cosserat;

namespace {

using Clock = std::chrono::steady_clock;

// Levenberg-Marquardt shooting with a forward-difference Jacobian (a standard black-box solver).
ShootResult shoot_lm(const Rod& rod, const Joints& q, const Vec3& F, Vec3& u0, double tol = 1e-3, int steps = 100) {
    ShootResult res;
    auto eval = [&](const Vec3& u) {
        ++res.integrations;
        return residual(rod, integrate(rod, q, u, F, steps));
    };
    Vec3 e = eval(u0);
    double mu = 1e-3;
    for (int it = 0; it < 100; ++it) {
        if (norm(e) < tol) {
            res.converged = true;
            break;
        }
        double J[9];
        for (int k = 0; k < 3; ++k) {
            Vec3 up = u0;
            const double h = 1e-7 * std::max(1.0, std::abs(u0[k]));
            up[k] += h;
            const Vec3 ep = eval(up);
            for (int i = 0; i < 3; ++i) J[3 * i + k] = (ep[i] - e[i]) / h;
        }
        for (int tries = 0; tries < 10; ++tries) {
            // (J^T J + mu I) d = -J^T e
            double A[9], b[3];
            for (int i = 0; i < 3; ++i) {
                b[i] = 0;
                for (int k = 0; k < 3; ++k) b[i] -= J[3 * k + i] * e[k];
                for (int j = 0; j < 3; ++j) {
                    A[3 * i + j] = (i == j) ? mu : 0.0;
                    for (int k = 0; k < 3; ++k) A[3 * i + j] += J[3 * k + i] * J[3 * k + j];
                }
            }
            const double c00 = A[4] * A[8] - A[5] * A[7], c01 = A[5] * A[6] - A[3] * A[8],
                         c02 = A[3] * A[7] - A[4] * A[6];
            const double det = A[0] * c00 + A[1] * c01 + A[2] * c02;
            const double Ai[9] = {c00, A[2] * A[7] - A[1] * A[8], A[1] * A[5] - A[2] * A[4],
                                  c01, A[0] * A[8] - A[2] * A[6], A[2] * A[3] - A[0] * A[5],
                                  c02, A[1] * A[6] - A[0] * A[7], A[0] * A[4] - A[1] * A[3]};
            Vec3 ut = u0;
            for (int i = 0; i < 3; ++i) ut[i] += (Ai[3 * i] * b[0] + Ai[3 * i + 1] * b[1] + Ai[3 * i + 2] * b[2]) / det;
            const Vec3 et = eval(ut);
            if (norm(et) < norm(e)) {
                u0 = ut, e = et, mu = std::max(mu * 0.3, 1e-9);
                break;
            }
            mu *= 10.0;
        }
        res.iterations = it + 1;
    }
    return res;
}

struct Scenario {
    Rod rod;
    double beta0 = -0.2;      // initial base translation [m]
    double velocity = 0.010;  // insertion velocity [m/s]
    double omega = 2 * kPi / 10.0;  // rotation rate [rad/s]
    double duration = 10.0;
    double dt = 0.005;
};

Joints joints(const Scenario& sc, double t) { return {sc.beta0 + sc.velocity * t, sc.omega * t}; }
Vec3 force(double t) {
    const double w = 2 * kPi / 10.0;
    return {std::sin(w * t), std::cos(w * t), std::sin(w * t)};
}

enum Method { OBS = 0, LM = 1, QN = 2, NM = 3, NMETH = 4 };
const char* kNames[NMETH] = {"observer", "levenberg_marquardt", "quasi_newton", "nelder_mead"};

struct Sample {
    double t;
    Joints q;
    Vec3 F, tip_ref;
    Vec3 tip[NMETH];
    double eps[NMETH], time[NMETH], tip_err[NMETH];
    int integrations[NMETH];
};

std::vector<Sample> run(const Scenario& sc, std::vector<std::pair<double, std::vector<Vec3>>>* shapes = nullptr) {
    ObserverConfig oc;
    oc.dt = sc.dt;
    Observer obs(sc.rod, oc);
    Vec3 u_ref = {0, 0, 0}, u_lm = {0, 0, 0}, u_qn = {0, 0, 0}, u_nm = {0, 0, 0};
    std::vector<Sample> out;
    const int K = static_cast<int>(std::round(sc.duration / sc.dt));
    for (int k = 0; k <= K; ++k) {
        Sample S{};
        S.t = k * sc.dt;
        S.q = joints(sc, S.t);
        S.F = force(S.t);
        shoot_newton(sc.rod, S.q, S.F, u_ref);
        const Solution ref = integrate(sc.rod, S.q, u_ref, S.F, 100, shapes != nullptr);
        S.tip_ref = ref.tip;

        auto finish = [&](int m, const Solution& s, Clock::time_point t0, int n) {
            S.time[m] = std::chrono::duration<double>(Clock::now() - t0).count();
            S.tip[m] = s.tip;
            S.eps[m] = norm(residual(sc.rod, s));
            S.tip_err[m] = norm({s.tip[0] - ref.tip[0], s.tip[1] - ref.tip[1], s.tip[2] - ref.tip[2]});
            S.integrations[m] = n;
        };
        {   // observer: one integration per sample with the current estimate, then the update
            const auto t0 = Clock::now();
            const Solution s = obs.step(S.q, S.F);
            finish(OBS, s, t0, 1);
        }
        {
            const auto t0 = Clock::now();
            const auto r = shoot_lm(sc.rod, S.q, S.F, u_lm);
            finish(LM, integrate(sc.rod, S.q, u_lm, S.F), t0, r.integrations + 1);
        }
        {
            const auto t0 = Clock::now();
            const auto r = shoot_bfgs(sc.rod, S.q, S.F, u_qn);
            finish(QN, integrate(sc.rod, S.q, u_qn, S.F), t0, r.integrations + 1);
        }
        {
            const auto t0 = Clock::now();
            const auto r = shoot_nelder_mead(sc.rod, S.q, S.F, u_nm);
            finish(NM, integrate(sc.rod, S.q, u_nm, S.F), t0, r.integrations + 1);
        }
        if (shapes && k % 200 == 0) shapes->push_back({S.t, ref.backbone});
        out.push_back(S);
    }
    return out;
}

struct Stats {
    double mean = 0, sd = 0, max = 0;
};
Stats stats(const std::vector<double>& v, std::size_t from = 0) {
    Stats s;
    const double n = static_cast<double>(v.size() - from);
    for (std::size_t i = from; i < v.size(); ++i) s.mean += v[i] / n, s.max = std::max(s.max, v[i]);
    for (std::size_t i = from; i < v.size(); ++i) s.sd += (v[i] - s.mean) * (v[i] - s.mean) / n;
    s.sd = std::sqrt(s.sd);
    return s;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out = argc > 1 ? argv[1] : "results";

    // ---- 1. main simulation (Figs. 3-4) ----
    Scenario base;
    std::vector<std::pair<double, std::vector<Vec3>>> shapes;
    // run twice and keep the second run, so all methods are timed with warm caches
    run(base);
    const auto traj = run(base, &shapes);
    {
        std::ofstream f(out + "/trajectory.csv");
        f << "t,beta,theta,Fx,Fy,Fz,ref_x,ref_y,ref_z";
        for (const char* n : kNames)
            f << "," << n << "_x," << n << "_y," << n << "_z," << n << "_eps," << n << "_time," << n << "_tip_err,"
              << n << "_integrations";
        f << "\n";
        for (const auto& S : traj) {
            f << S.t << "," << S.q.beta << "," << S.q.theta << "," << S.F[0] << "," << S.F[1] << "," << S.F[2] << ","
              << S.tip_ref[0] << "," << S.tip_ref[1] << "," << S.tip_ref[2];
            for (int m = 0; m < NMETH; ++m)
                f << "," << S.tip[m][0] << "," << S.tip[m][1] << "," << S.tip[m][2] << "," << S.eps[m] << ","
                  << S.time[m] << "," << S.tip_err[m] << "," << S.integrations[m];
            f << "\n";
        }
        std::ofstream g(out + "/shapes.csv");
        g << "t,x,y,z\n";
        for (const auto& [t, bb] : shapes)
            for (const auto& p : bb) g << t << "," << p[0] << "," << p[1] << "," << p[2] << "\n";
    }

    // convergence of the observer: first sample at which the tip error stays below 1 mm
    double t_conv = 0;
    for (const auto& S : traj)
        if (S.tip_err[OBS] > 1e-3) t_conv = S.t + base.dt;
    const std::size_t after = static_cast<std::size_t>(std::round(t_conv / base.dt));

    // ---- 2. Table II: 20 runs with different rods and rotation rates ----
    std::vector<std::vector<Sample>> runs(20);
    std::vector<Scenario> scen(20);
    {
        std::mt19937 g(21);
        auto U = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(g); };
        for (int i = 0; i < 20; ++i) {
            Scenario& sc = scen[i];
            sc.rod.outer_diameter = U(2.0e-3, 4.0e-3);
            sc.rod.inner_diameter = sc.rod.outer_diameter - U(0.6e-3, 1.2e-3);
            sc.rod.length = U(0.35, 0.45);
            sc.rod.ustar = {U(8.0, 16.0), U(2.0, 7.0), 0.0};
            sc.omega = U(kPi / 50.0, kPi / 5.0);
        }
        std::vector<std::thread> pool;
        const unsigned nt = std::max(1u, std::thread::hardware_concurrency() / 2);
        for (unsigned w = 0; w < nt; ++w)
            pool.emplace_back([&, w] {
                for (int i = static_cast<int>(w); i < 20; i += static_cast<int>(nt)) runs[i] = run(scen[i]);
            });
        for (auto& t : pool) t.join();
    }

    // ---- metrics ----
    std::ofstream j(out + "/metrics.json");
    std::printf("main run: observer converges (tip error < 1 mm) after %.3f s\n", t_conv);
    j << "{\n  \"main\": {\n    \"observer_convergence_s\": " << t_conv << ",\n";
    for (int m = 0; m < NMETH; ++m) {
        std::vector<double> e, tm, te, ni;
        for (const auto& S : traj)
            e.push_back(S.eps[m]), tm.push_back(S.time[m]), te.push_back(S.tip_err[m]), ni.push_back(S.integrations[m]);
        const std::size_t from = m == OBS ? after : 0;
        const Stats se = stats(e, from), st = stats(tm, from), sp = stats(te, from), si = stats(ni, from);
        j << "    \"" << kNames[m] << "\": {\"eps_mean\": " << se.mean << ", \"eps_std\": " << se.sd
          << ", \"eps_max\": " << se.max << ", \"time_mean_s\": " << st.mean << ", \"time_std_s\": " << st.sd
          << ", \"tip_err_mean_mm\": " << 1e3 * sp.mean << ", \"tip_err_max_mm\": " << 1e3 * sp.max
          << ", \"integrations_mean\": " << si.mean << "}" << (m + 1 < NMETH ? "," : "") << "\n";
        std::printf("%-20s |eps| %.4f +- %.4f 1/m   tip err %.3f mm (max %.3f)   time %8.1f +- %6.1f us   "
                    "integrations %.1f\n",
                    kNames[m], se.mean, se.sd, 1e3 * sp.mean, 1e3 * sp.max, 1e6 * st.mean, 1e6 * st.sd, si.mean);
    }
    j << "  },\n  \"table2\": {\n";
    std::printf("\nTable II (20 runs)\n");
    auto settle = [&](const std::vector<Sample>& r) {  // first sample after which the observer stays < 1 mm
        std::size_t k0 = 0;
        for (std::size_t k = 0; k < r.size(); ++k)
            if (r[k].tip_err[OBS] > 1e-3) k0 = k + 1;
        return k0;
    };
    std::ofstream t2(out + "/table2.csv");
    t2 << "run,outer_diameter,inner_diameter,length,ux,uy,omega";
    for (const char* n : kNames) t2 << "," << n << "_eps_mean," << n << "_time_mean," << n << "_tip_err_mean";
    t2 << ",observer_convergence_s\n";
    for (int i = 0; i < 20; ++i) {
        const auto& sc = scen[i];
        t2 << i << "," << sc.rod.outer_diameter << "," << sc.rod.inner_diameter << "," << sc.rod.length << ","
           << sc.rod.ustar[0] << "," << sc.rod.ustar[1] << "," << sc.omega;
        for (int m = 0; m < NMETH; ++m) {
            std::vector<double> e, tm, te;
            for (std::size_t k = m == OBS ? settle(runs[i]) : 0; k < runs[i].size(); ++k)
                e.push_back(runs[i][k].eps[m]), tm.push_back(runs[i][k].time[m]), te.push_back(runs[i][k].tip_err[m]);
            t2 << "," << stats(e).mean << "," << stats(tm).mean << "," << stats(te).mean;
        }
        t2 << "," << settle(runs[i]) * sc.dt << "\n";
    }
    for (int m = 0; m < NMETH; ++m) {
        std::vector<double> e, tm, te;
        for (const auto& r : runs)
            for (std::size_t k = m == OBS ? settle(r) : 0; k < r.size(); ++k)
                e.push_back(r[k].eps[m]), tm.push_back(r[k].time[m]), te.push_back(r[k].tip_err[m]);
        const Stats se = stats(e), st = stats(tm), sp = stats(te);
        j << "    \"" << kNames[m] << "\": {\"eps_mean\": " << se.mean << ", \"eps_std\": " << se.sd
          << ", \"time_mean_s\": " << st.mean << ", \"time_std_s\": " << st.sd
          << ", \"tip_err_mean_mm\": " << 1e3 * sp.mean << "}" << (m + 1 < NMETH ? "," : "") << "\n";
        std::printf("%-20s e_mean %.4f  sigma_e %.4f 1/m   t_mean %8.1f us  sigma_t %7.1f us   tip err %.3f mm\n",
                    kNames[m], se.mean, se.sd, 1e6 * st.mean, 1e6 * st.sd, 1e3 * sp.mean);
    }
    j << "  }\n}\n";
    return 0;
}
