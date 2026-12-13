<div align="center">

# Rapid Solution of Cosserat Rod Equations
### via a Nonlinear Partial Observer

**ICRA 2021**

Balint Thamo · Kev Dhaliwal · Mohsen Khadem

[![Paper](https://img.shields.io/badge/Paper-ICRA%202021-1f6feb?style=for-the-badge)](https://doi.org/10.1109/ICRA48506.2021.9561588)
[![C++](https://img.shields.io/badge/C%2B%2B-17-00599C?style=for-the-badge)](cpp)
[![Python](https://img.shields.io/badge/Python-package-3776AB?style=for-the-badge)](cosserat_observer)
[![MATLAB](https://img.shields.io/badge/MATLAB-script-e16737?style=for-the-badge)](matlab)

</div>

![Observer results](results/figures/hero.png)

*A pre-curved nitinol rod is pushed, rotated and loaded at its tip. The observer tracks the exact solution of the Cosserat rod equations with one integration per sample. It converges in 0.2 s and is then 6–66× faster than standard shooting solvers.*

Cosserat rod equations are the standard model for continuum and soft robots. Solving them means solving a boundary-value problem (BVP): the base pose is known, but the curvature is only known at the tip. This is usually done with a shooting method, which integrates the rod many times per sample. Instead, this work treats the unknown initial curvature **u(0)** as the state of a nonlinear observer. The observer is driven by the "measured" boundary-condition error at the tip, and converges exponentially to the BVP solution while integrating the rod **once per sample**.

## Method

**Cosserat rod (eq. 1).** With stiffness `K = diag(EI, EI, GJ)`, precurvature `u*` and tip force `F`:

```
r'(s) = R e3
R'(s) = R [u]x
u'(s) = -K^-1 ( [u]x K (u - u*) + [e3]x R^T F )
```

**Boundary conditions (eq. 2).** `r(0) = 0`, `R(0) = Rz(θ)`, `u(ℓ + β) = u*`. Here β and θ are the translation and rotation of the rod's base.

**Observable form (eqs. 3–9).** The sensitivities `Γ = ∂u(s)/∂u(0)` and `χ = ∂(RᵀF)/∂u(0)` are integrated along the rod with the model:

```
Γ'(s) = K^-1 ( [K(u - u*)]x Γ - [u]x K Γ - [e3]x χ ),     Γ(0) = I
χ'(s) = [R^T F]x Γ - [u]x χ,                               χ(0) = 0
```

**Observer (eqs. 10–12).** The error in the tip boundary condition drives the initial curvature:

```
ε(t)      = u(ℓ + β, t) - u*
du(0)/dt  = -P Γᵀ R ε
dP/dt     = -P Γᵀ R Γ P + Q,          Q = 30 I,  R = 120 I
```

- A Lyapunov argument shows that ε → 0 exponentially, so the observer converges to the BVP solution.
- Each sample needs one integration of the rod and its sensitivities, then the update above.
- P is advanced in its discrete form `P⁺ = (P⁻¹ + Δt ΓᵀRΓ)⁻¹ + Δt Q`, which keeps it positive definite at the 200 Hz sample rate.

## Results

The simulations follow Section IV of the paper.

**Rod (Table I).** A nitinol rod of length ℓ = 400 mm with outer and inner diameters of 3 mm and 2 mm. E = 70 GPa, G = 10 GPa, u* = [14, 5, 0] m⁻¹.

**Motion.**
- Pushed at 10 mm/s and rotated one full turn in 10 s.
- Loaded at the tip with `F(t) = [sin(2πt/10), cos(2πt/10), sin(2πt/10)]` N.
- Sampled at 200 Hz.

**Comparison.** Each sample is solved by the observer and by three shooting methods, each warm-started from the previous sample with a tolerance of 10⁻³: Levenberg–Marquardt, quasi-Newton (BFGS) and Nelder–Mead. Newton's method with the exact Jacobian Γ and a tolerance of 10⁻¹⁰ gives the reference solution.

### Trajectory and accuracy (Fig. 3)

![Trajectory](results/figures/trajectory.png)

Starting from a straight-rod guess, u(0) = 0, the observer converges in **0.2 s**. After that its mean tip error is **0.18 mm**, against the exact solution of a rod up to 300 mm long.

### Boundary-condition error and computation time (Fig. 4)

![Accuracy and time](results/figures/accuracy_time.png)

| Method | Rod integrations per sample | Time per sample | Speed-up of the observer |
|---|---|---|---|
| **Observer** | **1** | **8.5 µs** | — |
| Levenberg–Marquardt | 5.9 | 50.4 µs | **5.9×** |
| Quasi-Newton (BFGS) | 18.2 | 154 µs | **18×** |
| Nelder–Mead | 66.5 | 565 µs | **66×** |

The timings are for the C++ implementation on a single core.

### 20 rods and motions (Table II)

![Table II](results/figures/table2.png)

The study repeats the simulation 20 times with different rods and motions:
- outer diameters of 2–4 mm and wall thicknesses of 0.6–1.2 mm;
- lengths of 350–450 mm;
- precurvatures of 8–16 m⁻¹ and 2–7 m⁻¹;
- rotation rates between π/50 and π/5 rad/s.

| Method | e_mean [m⁻¹] | σ_e [m⁻¹] | t_mean [µs] | σ_t [µs] |
|---|---|---|---|---|
| **Observer** | 0.0234 | 0.0186 | **9.6** | **0.8** |
| Levenberg–Marquardt | 0.0000 | 0.0001 | 56.9 | 8.5 |
| Quasi-Newton (BFGS) | 0.0010 | 0.0009 | 175.7 | 61.7 |
| Nelder–Mead | 0.0006 | 0.0041 | 687.6 | 95.1 |

`e` is the boundary-condition error `‖u(ℓ+β) − u*‖`.
- **Accuracy:** across all 20 runs, the observer's mean tip error relative to the exact solution is **0.26 mm**. That is far below the 3–10 mm accuracy of Cosserat models measured in experiments.
- **Speed:** the observer is **6–72× faster** than the shooting methods, with the smallest spread in computation time.

## Repository layout

```
cpp/
  include/cosserat/rod.hpp       rod model (1)-(2) in the observable form (8)-(9), with Γ and χ
  include/cosserat/solvers.hpp   observer (10)-(12) and shooting methods
  src/simulate.cpp               simulation study (Figs. 3-4, Table II)
  tests/test_core.cpp            unit tests
cosserat_observer/               Python package: rod model, observer, reference solver
matlab/                          MATLAB implementation
tests/                           Python tests
scripts/plot_results.py          figures
results/                         simulation output (CSV, metrics.json, figures/)
example.py                       minimal Python example
```

## Usage

### C++

Requirements: a C++17 compiler. No other dependencies.

```bash
cd cpp
./build.sh                         # or: cmake -B build && cmake --build build
./build/cosserat_tests
./build/cosserat_simulate ../results
```

### Python

```bash
pip install -e .[plots,test]
python example.py
pytest tests
python scripts/plot_results.py results
```

```python
from cosserat_observer import Observer, Rod

rod = Rod()                                # Table I
observer = Observer(rod)                   # Q = 30 I, R = 120 I, dt = 5 ms
for beta, theta, F in stream:              # base translation, rotation, tip force at 200 Hz
    sol = observer.step(beta, theta, F)    # one integration: sol.tip, sol.backbone, sol.u_end
```

### MATLAB

Run `matlab/Cosserat_Rod_with_Observer.m`. It simulates the pushed and rotated rod under the time-varying tip force and plots the backbone and the tip trajectory.

The C++ and Python implementations agree to 12 significant digits.

## Citation

```bibtex
@inproceedings{thamo2021rapid,
  title     = {Rapid Solution of Cosserat Rod Equations via a Nonlinear Partial Observer},
  author    = {Thamo, Balint and Dhaliwal, Kev and Khadem, Mohsen},
  booktitle = {IEEE International Conference on Robotics and Automation (ICRA)},
  pages     = {9433--9438},
  year      = {2021},
  doi       = {10.1109/ICRA48506.2021.9561588}
}
```
