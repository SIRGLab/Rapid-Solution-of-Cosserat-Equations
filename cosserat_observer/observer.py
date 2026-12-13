"""Nonlinear partial observer, eqs. (10)-(12).

Per sample the rod is integrated once with the current estimate of u(0), and

    eps   = u(l + beta) - u*                    (10)
    du0   = -P Gamma^T R eps                    (11)
    dP    = -P Gamma^T R Gamma P + Q            (12)

with Q = q I and R = r I. P is advanced in its discrete form P+ = (P^-1 + dt Gamma^T R Gamma)^-1 + dt Q.
"""
import numpy as np

from .rod import integrate


class Observer:
    def __init__(self, rod, Q=30.0, R=120.0, P0=1.0, dt=0.005, steps=100):
        self.rod, self.Q, self.R, self.dt, self.steps = rod, Q, R, dt, steps
        self.u0 = np.zeros(3)
        self.P = P0 * np.eye(3)

    def step(self, beta, theta, F=(0.0, 0.0, 0.0)):
        """Solve the rod for the current estimate, then update u(0). Returns the solution."""
        sol = integrate(self.rod, beta, theta, self.u0, F, self.steps)
        eps = sol.u_end - self.rod.ustar
        G = sol.Gamma
        Pp = np.linalg.inv(np.linalg.inv(self.P) + self.dt * self.R * G.T @ G)
        self.u0 = self.u0 - self.dt * self.R * Pp @ G.T @ eps
        self.P = Pp + self.dt * self.Q * np.eye(3)
        return sol
