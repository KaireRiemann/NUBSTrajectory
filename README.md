# NUBSTrajectory

A lightweight C++ header-only implementation of **non-uniform B-spline (NUBS) trajectories** for minimum-control-effort trajectory generation.

> **NUBS** means **Non-Uniform B-Spline**. It is not NURBS: no rational weights are used.

## Research update · Block Thomas construction and time gradients

The experimental 3D solver reduces the linear system to **one unknown control
point per interior waypoint**. With 1,000 segments, it solves 999 rows for
either minimum jerk or minimum snap. It also computes gradients for all 1,000
segment durations with one transposed block solve.

Across 56 combinations of segment count, order and time grid, the block solver
had the lowest median backward time. With 1,000 nonuniform segments, it was
**1.40× faster than MINCO for minimum jerk and 1.53× faster for minimum snap**.
These measurements cover gradient propagation from prepared partial derivatives.
The public API examples below describe the library separately from this experiment.

### From control points to a block tridiagonal system

For $M$ segments and derivative order $s$, a clamped spline of degree $2s-1$
has $M+2s-1$ control points. Simple interior knots enforce continuity through
derivative order $2s-2$. At each endpoint, the prescribed position and
derivatives through order $s-1$ determine $s$ controls. Moving their contributions
to the right-hand side leaves $M+2s-1-2s=M-1$ unknowns per axis.

| Objective | Degree | Original NUBS LU | Block NUBS | Block width | MINCO |
| --- | ---: | ---: | ---: | ---: | ---: |
| Minimum jerk ($s=3$) | 5 | $M+5$ | **$M-1$** | $2$ | $6M$ |
| Minimum snap ($s=4$) | 7 | $M+7$ | **$M-1$** | $3$ | $8M$ |

All sizes count scalar equations per axis. The three coordinates share a
factorization. The reduced matrix has half-bandwidth $s-1$, so grouping
$s-1$ consecutive controls gives a **block tridiagonal** matrix. Each block
couples only to its immediate neighbors. The outer optimization variables
remain the interior waypoints $Q$ and segment durations $h$.

### How the backward pass works

Write the interior controls as $X$ and the reduced interpolation equations as
$A(h)X=R(Q,h)$. Given a scalar objective $J$, the block Thomas factors also
solve the following transposed system for the adjoint.

$$
A^\mathsf{T}\Lambda=\frac{\partial J}{\partial X},
\qquad
dJ=\left.dJ\right|_{X\text{ fixed}}+
\left\langle\Lambda,dR-(dA)X\right\rangle_F.
$$

The adjoint supplies the waypoint gradients. For the time gradients, the control
points of the first derivative spline encode the velocity contributions shared by adjacent
segments. Two sweeps reuse these contributions across knot interfaces, then
apply the local time-scaling and endpoint corrections. This gives all $M$
duration gradients without a separate solve per duration. Construction and
backward propagation both take $O(M)$ work for fixed $s$.

### Benchmark results

Median microseconds per call at **1,000 segments**. Lower is faster.
The last column divides MINCO time by block NUBS time.

| Grid | Stage | Order | Block NUBS | Full LU NUBS | MINCO | Speedup vs MINCO |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | Construction | 3 | **13.21** | 58.34 | 105.68 | 8.00× |
| Uniform | Construction | 4 | **28.72** | 85.70 | 190.00 | 6.62× |
| Nonuniform | Construction | 3 | **56.46** | 57.72 | 105.82 | 1.87× |
| Nonuniform | Construction | 4 | 123.51 | **85.20** | 188.29 | 1.52× |
| Uniform | Backward | 3 | **40.46** | 116.81 | 57.01 | 1.41× |
| Uniform | Backward | 4 | **61.76** | 181.70 | 95.44 | 1.55× |
| Nonuniform | Backward | 3 | **40.98** | 116.56 | 57.18 | 1.40× |
| Nonuniform | Backward | 4 | **61.31** | 183.24 | 93.84 | 1.53× |

**Nonuniform time gradients.** At 1,000 segments, changing from equal
durations to a longest-to-shortest ratio near 10 changed backward time by
less than 1.5% for both orders. Both grids return all waypoint and individual
duration gradients.

![Nonuniform grid, waypoint and independent duration gradients](research/velocity/results/full_lu/nonuniform_gradient.svg)

<details>
<summary>Uniform grid · independent duration gradients</summary>

![Uniform grid, waypoint and independent duration gradients](research/velocity/results/full_lu/uniform_gradient.svg)

</details>

**Construction.** Full LU was fastest for nonuniform minimum snap at all
tested sizes from 32 to 5,000 segments. The implementations return different
native representations. Full LU returns controls, block NUBS also prepares
normalized polynomial coefficients, and MINCO returns physical-time coefficients.
On uniform grids, block NUBS reuses the unit-grid factorization across calls.

![Nonuniform grid, trajectory construction](research/velocity/results/full_lu/nonuniform_construction.svg)

<details>
<summary>Uniform grid · repeated trajectory construction</summary>

![Uniform grid, trajectory construction](research/velocity/results/full_lu/uniform_construction.svg)

</details>

<details>
<summary>Uniform grid · one shared total duration</summary>

When the optimizer enforces $h_i=T/M$, the time gradient is
$dJ/dT=(1/M)\sum_i \partial J/\partial h_i$. Block NUBS computes this
direction directly. The two baselines compute all duration gradients and
take their mean. All methods still return the waypoint gradients.

![Uniform grid, waypoint gradients and one total-duration gradient](research/velocity/results/full_lu/uniform_total_gradient.svg)

</details>

**Measurement scope.** The [benchmark data](research/velocity/results/full_lu/timings.csv)
cover 14 sizes from 2 to 5,000 segments, two orders and two grids. The full LU
baseline uses [revision 7526d80](https://github.com/KaireRiemann/NUBSTrajectory/tree/7526d80fb0d4fdc25fc5052757b8943637e95397)
with all boundary rows intact. Each point is the median of 27 batch averages
on one Ryzen 7 9700X logical CPU using GCC 13.3, double precision and `-O3`.
The backward benchmark uses the same scalar objective in each native basis,
with sampling and conversion of partial derivatives outside the timer.
The maximum componentwise difference in duration gradients, scaled by
$\max(1, |x|, |y|)$, was $4.65\times10^{-10}$ on these inputs. The timings
exclude the outer optimizer and do not cover extreme duration ratios.

## Public API features

- Construct non-uniform B-spline trajectories from boundary states, intermediate waypoints, and segment durations.
- Support common minimum-control-effort system orders:
  - `s = 2`: minimum acceleration
  - `s = 3`: minimum jerk
  - `s = 4`: minimum snap
- Use degree:

$$
p = 2s - 1
$$

- Use control point count:

$$
N_c = M + 2s - 1
$$

where `M` is the number of trajectory segments.

- Evaluate position and derivatives.
- Compute minimum-control-effort energy:

$$
E = \int_0^T \|p^{(s)}(t)\|^2 dt
$$

- Propagate energy gradients to intermediate points and segment times.
- Propagate energy gradients to intermediate points and one fixed-ratio
  total-duration variable, avoiding per-segment time gradients in optimization
  loops that keep the time allocation ratios fixed.
- Provide both runtime-order and fixed-order APIs.
- Include focused tests against MINCO construction, energy, and gradient propagation.
- Include repeatable construction and gradient-validation benchmarks, together
  with scripts that render their results as SVG figures.

## Basic Form

The trajectory is represented as

$$
p(t) = \sum_{i=0}^{N_c-1} N_{i,p}(t; u(T)) C_i,
$$

where $N_{i,p}$ is the B-spline basis function, $u(T)$ is the open-clamped non-uniform knot vector generated from segment durations, and $C_i$ are control points.

The control points are recovered from a structured linear system:

$$
A(T) C = b(P).
$$

Here `A(T)` is assembled from the boundary and waypoint constraints, while `b(P)` contains the prescribed boundary states and intermediate waypoints. Since the B-spline basis has local support, this system is banded.

## Full LU baseline and control count

For a trajectory with `M` segments and system order `s`, the original full LU formulation solves for

$$
N_c = M + 2s - 1
$$

B-spline control points per dimension.

In a MINCO-style piecewise polynomial construction, each segment has `2s` polynomial coefficients per dimension, so the forward linear system size is

$$
2Ms.
$$

Therefore, for the same `M` and `s`, the NUBS forward construction system is smaller:

$$
M + 2s - 1 \quad \text{vs.} \quad 2Ms.
$$

This is one practical reason to use the B-spline representation: the external trajectory still satisfies the same boundary and waypoint constraints, while the forward construction solves a lower-dimensional banded system.

## Why It Is Equivalent to MINCO

MINCO usually represents the trajectory with piecewise polynomial coefficients. This project represents the same minimum-control-effort trajectory with a non-uniform B-spline basis.

For the same system order `s`, segment times, boundary states, and intermediate waypoint constraints, both formulations solve the same constrained minimum-control-effort problem. The difference is the internal basis:

- MINCO uses piecewise polynomial coefficients.
- NUBSTrajectory uses non-uniform B-spline control points.

Because both bases span the same polynomial trajectory space under the same constraints, the resulting trajectory, energy, and propagated gradients are numerically equivalent. The tests compare NUBS against MINCO for construction, energy, coefficient-space energy gradients, waypoint gradients, and time gradients.

The optimization variables remain the intermediate waypoints and segment
durations; NUBS recovers B-spline control points internally from the structured
system.

![Optimization variables used by B-spline, MINCO, and NUBS](docs/images/optimization_variable_comparison.svg)

## API

Include:

```cpp
#include "NUBSTrajectory.hpp"
```

Runtime-order API:

```cpp
nubs::NUBSTrajectory<3> traj(3); // Dim = 3, s = 3
```

Fixed-order API:

```cpp
nubs::CubicNUBS<3> cubic;     // NUBSTrajectoryT<3, 2>
nubs::QuinticNUBS<3> quintic; // NUBSTrajectoryT<3, 3>
nubs::SepticNUBS<3> septic;   // NUBSTrajectoryT<3, 4>
```

Uniform-time aliases:

```cpp
nubs::UniformCubicNUBS<3> uniform_cubic;
nubs::UniformQuinticNUBS<3> uniform_quintic;
nubs::UniformSepticNUBS<3> uniform_septic;

// Short aliases for the dedicated uniform B-spline construction path.
nubs::CubicUBS<3> cubic_ubs;
nubs::QuinticUBS<3> quintic_ubs;
nubs::SepticUBS<3> septic_ubs;
```

The fixed-order implementation uses compile-time Gauss rules, fixed-degree basis kernels, and fixed-degree matrix assembly. Its default timing-gradient path is **global adjoint + scalar reverse propagation**: it forms the derivative-control recurrence exactly, reverses its local divided differences and low-degree basis recurrence, and then applies the construction adjoint. Interior waypoint rows use the same scalar basis reverse; only the $O(s)$ endpoint derivative rows retain a small fixed-size jet. This avoids both a dense knot-by-duration Jacobian and carrying every local duration direction through every primitive basis operation. The runtime-order API retains scalar local AD, while dense analytic and finite-difference paths remain validation oracles. See [the gradient-performance note](docs/gradient_propagation_performance.md) for the measured trade-offs and remaining gap to MINCO.

For the production gradient API, call:

```cpp
double cost = 0.0;
Eigen::MatrixXd grad_points;
Eigen::VectorXd grad_times;
traj.getEnergyAndGrad(cost, grad_points, grad_times);
```

The propagated derivative is

$$
\frac{dE}{dT_k} =
\left.\frac{\partial E}{\partial T_k}\right|_C
- \lambda^\mathsf{T}\frac{\partial A}{\partial T_k}C,
\qquad A^\mathsf{T}\lambda = \frac{\partial E}{\partial C}.
$$

For degree $p$, the direct-energy spans affected by $T_k$ are exactly
$r \in [k-p+1, k+p-1] \cap [0,M-1]$. This locality bounds the work per
duration by the fixed spline order rather than the trajectory length.

For a smaller timing decision space, use the fixed-ratio total-duration path:

```cpp
Eigen::VectorXd ratios(3);
ratios << 1.0, 1.2, 1.0; // ratios do not need to sum to one

const double total_duration = 3.2;
traj.generateWithTotalDuration(P_inner, headState, tailState,
                               ratios, total_duration, control_points);

double cost = 0.0;
Eigen::MatrixXd grad_points;
double grad_total_duration = 0.0;
traj.getEnergyAndFixedRatioGrad(cost, grad_points, grad_total_duration);
```

This treats `T_i = total_duration * ratios_i / sum(ratios)` and returns a
single scalar time gradient. Internally the gradient path perturbs only the
total duration while preserving ratios, so it does not run the per-segment
time-gradient loop.

For uniform segment times, use the semantic alias and helper:

```cpp
nubs::UniformQuinticNUBS<3> uniform_traj;
uniform_traj.generateUniform(P_inner, headState, tailState,
                             total_duration, control_points);

double uniform_cost = 0.0;
Eigen::MatrixXd uniform_grad_points;
double uniform_grad_total_duration = 0.0;
uniform_traj.getEnergyAndUniformTimeGrad(uniform_cost,
                                         uniform_grad_points,
                                         uniform_grad_total_duration);
```

`UniformNUBSTrajectoryT` uses a reduced uniform-time construction path. The
first and last `S` control points are recovered directly from boundary states,
and only the `M - 1` interior control points are solved from a constant
factorized banded matrix cached by piece count.

## Usage Example

```cpp
#include "NUBSTrajectory.hpp"

#include <Eigen/Dense>

int main()
{
    constexpr int Dim = 3;
    constexpr int S = 3; // minimum jerk, degree p = 5

    nubs::NUBSTrajectoryT<Dim, S> traj;

    Eigen::MatrixXd headState(Dim, S);
    Eigen::MatrixXd tailState(Dim, S);

    // columns: position, velocity, acceleration
    headState.col(0) = Eigen::Vector3d(0.0, 0.0, 0.0);
    headState.col(1) = Eigen::Vector3d(0.0, 0.0, 0.0);
    headState.col(2) = Eigen::Vector3d(0.0, 0.0, 0.0);

    tailState.col(0) = Eigen::Vector3d(5.0, 3.0, 1.0);
    tailState.col(1) = Eigen::Vector3d(0.0, 0.0, 0.0);
    tailState.col(2) = Eigen::Vector3d(0.0, 0.0, 0.0);

    Eigen::MatrixXd P_inner(2, Dim);
    P_inner.row(0) = Eigen::RowVector3d(1.5, 1.0, 0.5);
    P_inner.row(1) = Eigen::RowVector3d(3.5, 2.5, 0.8);

    Eigen::VectorXd T(3);
    T << 1.0, 1.2, 1.0;

    Eigen::MatrixXd control_points;
    traj.generate(P_inner, headState, tailState, T, control_points);

    const double t = 1.5;
    Eigen::Vector3d pos = traj.evaluate(t, 0);
    Eigen::Vector3d vel = traj.evaluate(t, 1);
    Eigen::Vector3d acc = traj.evaluate(t, 2);
    Eigen::Vector3d jerk = traj.evaluate(t, 3);
    Eigen::Vector3d snap = traj.evaluate(t, 4);

    // Direct aliases are also available.
    pos = traj.getPos(t);
    vel = traj.getVel(t);
    acc = traj.getAcc(t);
    jerk = traj.getJerk(t);
    snap = traj.getSnap(t);
    double energy = traj.getEnergy();

    return 0;
}
```

For the dedicated uniform-time path, the polynomial evaluation cache also
supports batched derivative evaluation up to snap:

```cpp
Eigen::Vector3d p, v, a, j, snap;
uniform_traj.evaluatePVAJS(t, p, v, a, j, snap);
```

## Tests

Tests are split into separate executables under `src/`.

Main groups:

- Basic construction checks for `s = 2, 3, 4`
- Minimal API usage smoke test
- MINCO trajectory and energy comparisons
- Uniform-time comparisons against the vendored
  `include/large_scale_traj_opt/` implementation for minimum jerk and snap
- MINCO energy-gradient propagation comparisons
- Centered finite-difference gradient checks
- Generic vs fixed-order equivalence checks
- Local finite-difference vs full finite-difference checks
- Scalar Dual arithmetic, scalar-generic basis, and exact timing-stencil tests
- Local-AD gradients against dense analytic, full finite-difference, external
  finite-difference, and MINCO reference gradients
- Non-uniform timing-ratio robustness checks for $R=1,10,100,1000$, including
  interpolation residuals and banded-solver pivot statistics
- Small-duration robustness checks
- A small benchmark for `Dim = 3`, `s = 3`

Build and run:

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

Configuration switches are `NUBS_ENABLE_REFERENCE_FD`,
`NUBS_ENABLE_DENSE_ANALYTIC`, `NUBS_ENABLE_BENCHMARKS`,
`NUBS_ENABLE_PLANNER_TESTS` (off in this standalone repository), and
`NUBS_STRICT_NUMERICS`. The first two retain independent validation oracles;
they are not required by `getEnergyAndGrad`.

For the complete strict build, all validation tests, and fresh CSV outputs:

```bash
bash scripts/run_validation.sh build 20
```

The script writes `build/validation/nonuniform_construction.csv` and
`build/validation/energy_gradient_validation.csv`, plus the strong-ratio
robustness CSV and SVG figures under `build/validation/figures/`. The
repetition count is an argument; increase it for publication figures rather
than treating one noisy timing run as a performance result.

The large-scale optimizer comparison can also be run directly:

```bash
./bin/test_large_scale_uniform_compare
```

It checks uniform NUBS against `JerkOpt` and `SnapOpt` for objective and
sampled position/velocity/acceleration consistency, then prints construction
and evaluation timings.

### Earlier uniform construction benchmark

This comparison uses the full LU and dedicated uniform solvers. The block Thomas experiment appears above.

```bash
./bin/bench_large_scale_construction 1000 build/uniform_construction_speed.csv
python3 scripts/plot_uniform_construction_speed.py \
    build/uniform_construction_speed.csv \
    docs/images/uniform_construction_speed.svg
```

The plot compares uniform-time `NUBS` (the general non-uniform solver given
uniform durations), `UBS` (the dedicated reduced uniform-time B-spline path),
original `MINCO`, and the vendored `large_scale_traj_opt` implementation. The
two centered panels show `s = 3` and `s = 4` separately.

![Uniform-time construction speed](docs/images/uniform_construction_speed.svg)

## Reproducible Validation and Figures

The checked-in CSV files under `docs/data/` and SVG files under `docs/images/`
are reproducible from the following commands. The figure-rendering scripts
require Python 3 only; they use the standard library.

```bash
# Export NUBS-versus-MINCO trajectory and energy data, then render Figures 2--5.
./bin/export_equivalence_figure_data docs/data
python3 scripts/plot_paper_figures.py \
    --data-dir docs/data --image-dir docs/images

# Render the optimization-variable diagram.
python3 scripts/plot_optimization_variable_comparison.py \
    docs/images/optimization_variable_comparison.svg
```

The generated figures document the numerical equivalence with MINCO, compare
the NUBS and piecewise-polynomial system dimensions, show the banded NUBS
matrix structure, and illustrate the cached reduced matrix used by the
uniform-time path.

![NUBS and MINCO equivalence for a minimum-snap trajectory](docs/images/fig2_nubs_minco_equivalence.svg)

The dimension plot below counts every B-spline control, including the endpoint controls eliminated by the block solver.

![Full LU NUBS versus MINCO forward-system dimensions](docs/images/fig3_system_dimension_comparison.svg)

The non-uniform construction benchmark compares NUBS and MINCO for
`s = 3, 4` and `M = 2, 4, 8, 16, 32, 64` segments. Its first argument is the
number of repetitions per row and its optional second argument is the CSV
output path.

```bash
./bin/bench_nonuniform_construction 1000 \
    build/nonuniform_construction_speed.csv
python3 scripts/plot_nonuniform_construction_speed.py \
    build/nonuniform_construction_speed.csv \
    docs/images/nonuniform_construction_speed.svg
```

### Strongly Non-Uniform Duration Robustness

The reviewer-facing robustness benchmark holds the total duration and piece
count fixed, uses alternating short/long durations, and sweeps the
maximum-to-minimum duration ratio (R\in\{1,10,100,1000\}). It covers the
minimum-acceleration, minimum-jerk, and minimum-snap cases (`s = 2, 3, 4`).
For every deterministic problem it compares NUBS with the vendored MINCO
oracle and reports the maximum position and energy discrepancy, boundary and
waypoint residuals, derivative discrepancies at waypoints, one-sided
continuity jumps, full-system and reduced-uniform-system 2-norm condition
numbers, smallest LU pivot, and relative solve residual.

```bash
./bin/bench_nonuniform_robustness 20 \
    build/nonuniform_robustness.csv
python3 scripts/plot_nonuniform_robustness.py \
    build/nonuniform_robustness.csv build/nonuniform_robustness_figures
```

The error and conditioning plots use logarithmic vertical axes. The
uniform-time reduced matrix is intentionally plotted as a horizontal series:
for a fixed piece count it is independent of the non-uniform allocation ratio.

### Full LU energy gradient timing

The following benchmark uses identical preconstructed trajectories and shared
waypoint/duration decision variables. It separates (1) native direct-gradient
construction from (2) complete propagation to waypoint and duration gradients.
The direct terms deliberately remain in each method's internal coordinates
(B-spline controls for NUBS and polynomial coefficients for MINCO); the full
propagated gradient is compared numerically in the common decision variables.
For `NUBSTrajectoryT<s>`, the timed NUBS path uses an exact
derivative-control formulation.  It differentiates the local
divided-difference map and low-degree B-spline basis with scalar reverse
passes, then applies the construction adjoint.  Interior interpolation rows
of the construction system use the same scalar basis reverse; only the
constant number of endpoint derivative rows retain the small LocalJet path.

```bash
./bin/bench_gradient_propagation 500 \
    build/gradient_propagation_benchmark.csv
python3 scripts/plot_gradient_propagation_speed.py \
    build/gradient_propagation_benchmark.csv \
    build/gradient_propagation_speed.svg
```

To plot the historical scalar Local-AD, fused Local-Jet, exact Local-Jet, and
the final scalar-reverse NUBS kernels from separately retained benchmark CSV
files, use:

```bash
python3 scripts/plot_gradient_kernel_comparison.py \
    scalar_gradient.csv fused_gradient.csv exact_gradient.csv \
    scalar_reverse_gradient.csv gradient_kernel_comparison.svg
```

For gradient validation, run the following benchmark. It reports the maximum,
RMS, and relative errors of NUBS energy gradients against both centered finite
differences and MINCO; its arguments follow the same `runs [csv-path]` form.

```bash
./bin/bench_energy_gradient_validation 100 \
    build/energy_gradient_validation.csv
```

## Repository Layout

- `include/NUBSTrajectory.hpp`: stable umbrella header and trajectory API
- `include/nubs/`: independently testable banded solver, Dual scalar,
  scalar-generic basis kernel, and exact timing-stencil modules
- `include/gcopter/`: vendored MINCO-related headers used for comparison tests
- `include/large_scale_traj_opt/`: vendored headers from
  `ZJU-FAST-Lab/large_scale_traj_optimizer` used for uniform-time comparison
- `include/tools/`: test helpers and MINCO adapter
- `src/`: test, benchmark, and data-export entry points
- `scripts/`: SVG plotting and figure-generation scripts
- `docs/data/`: checked-in reproducibility data
- `docs/images/`: checked-in generated figures

## Acknowledgments

- B-spline theory provides the basis representation, derivative evaluation, and local support properties used by this implementation.
- MINCO is used as an important reference for construction and gradient propagation. See [Geometrically Constrained Trajectory Optimization for Multicopters](https://ieeexplore.ieee.org/document/9765821).
- This project was inspired by the minimum-control-effort / minimum-norm trajectory solving idea in [Bziyue/SplineTrajectory](https://github.com/Bziyue/SplineTrajectory).
