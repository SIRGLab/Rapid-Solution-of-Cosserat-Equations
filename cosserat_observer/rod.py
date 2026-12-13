"""Cosserat rod model (eqs. 1-2) in the observable form of eqs. (8)-(9).

The rod is integrated from its base as an initial-value problem in the unknown initial curvature
u(0). The sensitivities Gamma = du(s)/du(0) (3a) and chi = d(R^T F)/du(0) (3b) are integrated
alongside with eqs. (5) and (7), from Gamma(0) = I and chi(0) = 0.
"""
from dataclasses import dataclass, field

import numpy as np


def skew(a):
    return np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])


E3X = skew([0.0, 0.0, 1.0])


@dataclass
class Rod:
    length: float = 0.400            # l [m]
    outer_diameter: float = 3.0e-3   # [m]
    inner_diameter: float = 2.0e-3   # [m]
    E: float = 70e9                  # Young's modulus [Pa]
    G: float = 10e9                  # shear modulus [Pa]
    ustar: np.ndarray = field(default_factory=lambda: np.array([14.0, 5.0, 0.0]))  # u* [1/m]

    @property
    def I(self):
        ro, ri = 0.5 * self.outer_diameter, 0.5 * self.inner_diameter
        return np.pi / 4.0 * (ro ** 4 - ri ** 4)

    @property
    def J(self):
        return 2.0 * self.I

    @property
    def K(self):
        return np.diag([self.E * self.I, self.E * self.I, self.G * self.J])


@dataclass
class Solution:
    tip: np.ndarray        # r(l + beta)
    u_end: np.ndarray      # u(l + beta)
    Gamma: np.ndarray      # Gamma(l + beta)
    backbone: np.ndarray   # (steps + 1) x 3


def _rhs(y, K, Kinv, ustar, F):
    u, R, G, chi = y[0:3], y[6:15].reshape(3, 3), y[15:24].reshape(3, 3), y[24:33].reshape(3, 3)
    f = R.T @ F
    m = K @ (u - ustar)
    du = -Kinv @ (skew(u) @ m + E3X @ f)                             # (1c)
    dR = R @ skew(u)                                                 # (1b)
    dG = Kinv @ (skew(m) @ G - skew(u) @ K @ G - E3X @ chi)          # (5)
    dchi = skew(f) @ G - skew(u) @ chi                               # (7)
    return np.concatenate([du, R[:, 2], dR.ravel(), dG.ravel(), dchi.ravel()])  # (1a): r' = R e3


def integrate(rod, beta, theta, u0, F=(0.0, 0.0, 0.0), steps=100):
    """Integrate eqs. (8a)-(8d) with the boundary values (9) by RK4 over s in [0, l + beta]."""
    K = rod.K
    Kinv = np.linalg.inv(K)
    F = np.asarray(F, dtype=float)
    c, s = np.cos(theta), np.sin(theta)
    y = np.concatenate([np.asarray(u0, dtype=float), np.zeros(3),
                        np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]]).ravel(),   # (9b)
                        np.eye(3).ravel(), np.zeros(9)])                          # (9c), (9d)
    h = (rod.length + beta) / steps
    pts = [np.zeros(3)]
    for _ in range(steps):
        k1 = _rhs(y, K, Kinv, rod.ustar, F)
        k2 = _rhs(y + 0.5 * h * k1, K, Kinv, rod.ustar, F)
        k3 = _rhs(y + 0.5 * h * k2, K, Kinv, rod.ustar, F)
        k4 = _rhs(y + h * k3, K, Kinv, rod.ustar, F)
        y = y + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        pts.append(y[3:6].copy())
    return Solution(y[3:6].copy(), y[0:3].copy(), y[15:24].reshape(3, 3).copy(), np.array(pts))


def shoot_newton(rod, beta, theta, F=(0.0, 0.0, 0.0), u0=None, tol=1e-10, steps=100, max_iter=50):
    """Reference solution of the BVP: Newton's method on u(0) with the exact Jacobian Gamma(l + beta)."""
    u0 = np.zeros(3) if u0 is None else np.asarray(u0, dtype=float).copy()
    sol = integrate(rod, beta, theta, u0, F, steps)
    e = sol.u_end - rod.ustar
    for _ in range(max_iter):
        if np.linalg.norm(e) < tol:
            break
        d = np.linalg.solve(sol.Gamma, e)
        t = 1.0
        for _ in range(20):
            ut = u0 - t * d
            st = integrate(rod, beta, theta, ut, F, steps)
            et = st.u_end - rod.ustar
            if np.linalg.norm(et) < np.linalg.norm(e):
                break
            t *= 0.5
        u0, sol, e = ut, st, et
    return u0
