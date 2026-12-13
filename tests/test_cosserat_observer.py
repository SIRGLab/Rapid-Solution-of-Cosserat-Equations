import numpy as np

from cosserat_observer import Observer, Rod, integrate, shoot_newton

F = [0.6, -0.8, 0.4]


def test_matches_cpp_reference():
    u = shoot_newton(Rod(), -0.15, 0.7, F)
    np.testing.assert_allclose(u, [13.637732699147, 4.949811275368, -0.617447731022], atol=1e-9)
    tip = integrate(Rod(), -0.15, 0.7, u, F).tip
    np.testing.assert_allclose(tip, [0.106719190359, -0.076622982879, -0.030017478301], atol=1e-11)


def test_gamma_matches_finite_differences():
    rod, u0 = Rod(), np.array([10.0, 3.0, 0.5])
    G = integrate(rod, -0.15, 0.7, u0, F, 60).Gamma
    for k in range(3):
        e = np.zeros(3)
        e[k] = 1e-6
        d = (integrate(rod, -0.15, 0.7, u0 + e, F, 60).u_end - integrate(rod, -0.15, 0.7, u0 - e, F, 60).u_end) / 2e-6
        np.testing.assert_allclose(d, G[:, k], atol=1e-6)


def test_observer_converges_to_bvp_solution():
    rod = Rod()
    u_ref = shoot_newton(rod, -0.15, 0.7, F)
    obs = Observer(rod, steps=40)
    for _ in range(150):
        obs.step(-0.15, 0.7, F)
    np.testing.assert_allclose(obs.u0, shoot_newton(rod, -0.15, 0.7, F, steps=40), atol=1e-6)
    assert np.linalg.norm(obs.u0 - u_ref) < 0.05


def test_observer_tracks_moving_rod():
    rod, obs, dt = Rod(), Observer(Rod(), steps=40), 0.005
    u = np.zeros(3)
    for k in range(400):
        t = k * dt
        beta, theta = -0.2 + 0.01 * t, 2 * np.pi * t / 10
        f = [np.sin(2 * np.pi * t / 10), np.cos(2 * np.pi * t / 10), np.sin(2 * np.pi * t / 10)]
        sol = obs.step(beta, theta, f)
    u = shoot_newton(rod, beta, theta, f, steps=40)
    assert np.linalg.norm(sol.tip - integrate(rod, beta, theta, u, f, 40).tip) < 1e-3
