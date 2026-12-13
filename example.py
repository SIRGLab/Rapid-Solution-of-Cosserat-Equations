"""A pre-curved rod pushed and rotated under a time-varying tip force (Section IV of the paper).

The observer solves the Cosserat rod equations with a single integration per sample and is compared
with the exact boundary-value solution.
"""
import time

import numpy as np

from cosserat_observer import Observer, Rod, integrate, shoot_newton

rod = Rod()                      # Table I: nitinol rod, 3/2 mm diameters, u* = [14, 5, 0] 1/m
observer = Observer(rod)         # Q = 30 I, R = 120 I, 200 Hz
dt, u_ref = 0.005, np.zeros(3)
tips, refs, t_obs = [], [], 0.0

for k in range(int(10 / dt) + 1):
    t = k * dt
    beta, theta = -0.2 + 0.010 * t, 2 * np.pi * t / 10                     # push 10 mm/s, rotate 1 turn / 10 s
    F = np.array([np.sin(2 * np.pi * t / 10), np.cos(2 * np.pi * t / 10), np.sin(2 * np.pi * t / 10)])
    t0 = time.perf_counter()
    sol = observer.step(beta, theta, F)                                    # one rod integration
    t_obs += time.perf_counter() - t0
    u_ref = shoot_newton(rod, beta, theta, F, u0=u_ref)                    # exact BVP solution
    tips.append(sol.tip)
    refs.append(integrate(rod, beta, theta, u_ref, F).tip)

err = 1e3 * np.linalg.norm(np.array(tips) - np.array(refs), axis=1)
settled = np.argmax(err < 1.0)
print(f"observer converged after {settled * dt:.3f} s; tip error afterwards "
      f"{err[settled:].mean():.3f} mm (max {err[settled:].max():.3f} mm)")
print(f"observer time per sample: {1e3 * t_obs / len(tips):.2f} ms (Python)")

try:
    import matplotlib.pyplot as plt

    ax = plt.figure(figsize=(6, 6)).add_subplot(projection="3d")
    ax.plot(*np.array(refs).T, "k-", lw=4, alpha=0.4, label="BVP solution")
    ax.plot(*np.array(tips).T, color="#257de0", lw=2, label="observer")
    ax.set_xlabel("x [m]"), ax.set_ylabel("y [m]"), ax.set_zlabel("z [m]")
    ax.legend()
    plt.show()
except ImportError:
    pass
