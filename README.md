# NUBSTrajectory

Header-only C++17 / Eigen implementation of non-uniform B-spline trajectories.
NUBS means **non-uniform B-spline**, without rational weights.

For fixed positive segment durations, intermediate waypoint positions and clamped
endpoint derivatives, this library constructs the same minimum-control-effort
trajectory as MINCO. Outer optimization variables remain waypoints and durations.
B-spline controls are internal variables.

## Block Thomas construction and time gradients

The 3D solver `nubs::BlockTrajectory<S>` reduces the linear system to **one unknown control
point per interior waypoint**. With 1,000 segments, it solves 999 rows for
either minimum jerk or minimum snap. It also computes gradients for all 1,000
segment durations with one transposed block solve.

Across 56 combinations of segment count, order and time grid, the block solver
had the lowest median backward time. With 1,000 nonuniform segments, it was
**1.40× faster than MINCO for minimum jerk and 1.53× faster for minimum snap**.
These measurements cover gradient propagation from prepared partial derivatives.

### Use the block solver

For C++17 projects, add the repository with `add_subdirectory(NUBSTrajectory)`
and link `nubs::trajectory` (or the existing `nubs_trajectory` target).
Alternatively, put `include/` and Eigen on the compiler include path.

```cpp
#include <NUBSTrajectory.hpp>

nubs::BlockTrajectory<3> trajectory; // 3D minimum jerk, 2x2 blocks
Eigen::MatrixXd head = Eigen::MatrixXd::Zero(3, 3), tail = head;
tail(0, 0) = 3.0;
Eigen::MatrixXd q(2, 3);
q << 1, 0.3, 0, 2, -0.2, 0;
Eigen::VectorXd h(3);
h << 0.8, 1.2, 1.0;
trajectory.generate(q, head, tail, h);
const auto& coefficients = trajectory.normalizedCoefficients();
```

See the [complete block example](examples/block_trajectory.cpp) for a sampled
objective and `backward()`. Change the order to 4 and supply four columns of
endpoint data for minimum snap. Both compact variants share the same interface.

| Public type | Linear solver | Intended use |
| --- | --- | --- |
| `nubs::QuinticNUBS<Dim>` | Clamped band LU | General API, arbitrary dimension, control output |
| `nubs::CompactTrajectory<S>` | Compact band LU | 3D normalized coefficients and adjoints |
| `nubs::BlockTrajectory<S>` | Block Thomas | Same compact API with the block solver used in the figures |
| `nubs::DirectTrajectory<S>` | Compact band LU by default | 3D direct sampling and fused objectives |

The compact and direct types accept `S = 2, 3, 4`. For unusually uneven time
grids, both can fall back to the general solver. Check `usesFallback()` after
generation. Existing trajectory types retain their default solver.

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

![Nonuniform grid, waypoint and independent duration gradients](docs/images/full_lu/nonuniform_gradient.svg)

<details>
<summary>Uniform grid · independent duration gradients</summary>

![Uniform grid, waypoint and independent duration gradients](docs/images/full_lu/uniform_gradient.svg)

</details>

**Construction.** Full LU was fastest for nonuniform minimum snap at all
tested sizes from 32 to 5,000 segments. The implementations return different
native representations. Full LU returns controls, block NUBS also prepares
normalized polynomial coefficients, and MINCO returns physical-time coefficients.
On uniform grids, block NUBS reuses the unit-grid factorization across calls.

![Nonuniform grid, trajectory construction](docs/images/full_lu/nonuniform_construction.svg)

<details>
<summary>Uniform grid · repeated trajectory construction</summary>

![Uniform grid, trajectory construction](docs/images/full_lu/uniform_construction.svg)

</details>

<details>
<summary>Uniform grid · one shared total duration</summary>

When the optimizer enforces $h_i=T/M$, the time gradient is
$dJ/dT=(1/M)\sum_i \partial J/\partial h_i$. Block NUBS computes this
direction directly. The two baselines compute all duration gradients and
take their mean. All methods still return the waypoint gradients.

![Uniform grid, waypoint gradients and one total-duration gradient](docs/images/full_lu/uniform_total_gradient.svg)

</details>

**Measurement scope.** The [benchmark data](docs/data/full_lu/timings.csv)
cover 14 sizes from 2 to 5,000 segments, two orders and two grids. The full LU
baseline uses [revision 7526d80](https://github.com/KaireRiemann/NUBSTrajectory/tree/7526d80fb0d4fdc25fc5052757b8943637e95397)
with all boundary rows intact. Each point is the median of 27 batch averages
on one Ryzen 7 9700X logical CPU using GCC 13.3, double precision and `-O3`.
The backward benchmark uses the same scalar objective in each native basis,
with sampling and conversion of partial derivatives outside the timer.
The maximum componentwise difference in duration gradients, scaled by
$\max(1, |x|, |y|)$, was $4.65\times10^{-10}$ on these inputs. The timings
exclude the outer optimizer and do not cover extreme duration ratios.

## Solver implementations

The [block Thomas implementation](include/nubs/solver/block_thomas.hpp) uses the
[compact trajectory backend](include/nubs/compact.hpp) with a different linear solver.
Both compact and direct evaluation use the same [interpolation and adjoint
workspace](include/nubs/detail/interpolation_core.hpp). To combine direct
sampling with block solves, include the umbrella header and select
`nubs::DirectTrajectory<3, nubs::solver::BlockThomas<2>>` for minimum jerk.
See the [block factorization](research/velocity/BLOCK_THOMAS.md) and
[benchmark protocol](research/velocity/FULL_LU.md) for the derivation and validation.

| System order | Degree | Energy | Full controls per dimension | Factorized interior system |
| --- | --- | --- | --- | --- |
| `s=2` | 3 | squared acceleration | `M+3` | `M-1`, tridiagonal |
| `s=3` | 5 | squared jerk | `M+5` | `M-1`, pentadiagonal |
| `s=4` | 7 | squared snap | `M+7` | `M-1`, heptadiagonal |

Simple interior knots encode continuity through order `2s-2`, including the natural
optimality conditions. Endpoint and waypoint equations form a banded interpolation
system. Two triangular endpoint blocks are eliminated before factoring the interior
system. The reduced interpolation matrix is generally **nonsymmetric**.
Each solver reuses its factors for the transpose solve.

For 3D trajectories, the optional [CompactTrajectory](include/nubs/compact.hpp)
backend combines this reduced solve with a two-pass interface velocity calculation.
[PvaGrid](include/nubs/pva_grid.hpp) caches normalized position, velocity and
acceleration bases for trapezoidal penalties. See the [usage example, numerical
limits and matched MINCO timings](research/velocity/COMPACT.md). The existing
trajectory types keep their original behavior.

[DirectTrajectory](include/nubs/direct.hpp) supports derivative-control sampling,
span-local Taylor evaluation and optional shared endpoint quadrature. See the
[derivation, API example and benchmarks](research/velocity/DIRECT.md) for the
accuracy guard and the measured trade-offs on different time grids.

## Build and validate

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DNUBS_STRICT_NUMERICS=ON
cmake --build build --parallel 3
ctest --test-dir build --output-on-failure
./build/bin/test_usage_example
./build/bin/example_block_trajectory
```

Executables belong to their build directory (`build/bin`), so independent Release,
sanitizer and baseline builds cannot overwrite each other's binaries.

The consolidated test suite retains
construction, MINCO equivalence, finite-difference and independent gradient checks.
`test_reduced_backward` additionally checks reduced primal/transpose solves and a
general sampled objective with nonzero endpoint derivatives and explicit absolute
time dependence, including runtime-order and uniform-to-nonuniform transitions.
`compare_complete_gradient --check` adds independent NUBS/MINCO finite differences
for full sampled objectives, independent segment times and a shared uniform total
time. The default standalone build registers 16 CTest checks, including both examples.

Options:

- `BUILD_TESTING`: build standalone tests and examples. Downstream consumers
  using `add_subdirectory` get only the library by default.
- `NUBS_STRICT_NUMERICS`: treat test compiler warnings as errors.
- `NUBS_ENABLE_REFERENCE_FD`, `NUBS_ENABLE_DENSE_ANALYTIC`: enable the combined
  reference-oracle test. Reference API implementations remain available in headers.
- `NUBS_ENABLE_BENCHMARKS`: build benchmarks and figure-data exporters.

For the validation tables and plots, run

```sh
bash scripts/run_validation.sh build 500
```

## Construct and evaluate with the general API

```cpp
#include "NUBSTrajectory.hpp"

nubs::QuinticNUBS<3> trajectory;
Eigen::MatrixXd head = Eigen::MatrixXd::Zero(3, 3); // columns: p, v, a
Eigen::MatrixXd tail = head;
tail(0, 0) = 3.0;
Eigen::MatrixXd waypoints(2, 3);
waypoints << 1, 0.3, 0, 2, -0.2, 0;
Eigen::VectorXd durations(3);
durations << 0.8, 1.2, 1.0;
Eigen::MatrixXd controls;
trajectory.generate(waypoints, head, tail, durations, controls);

auto position = trajectory.evaluate(0.4);
auto velocity = trajectory.evaluate(0.4, 1);
auto midpoint = trajectory.evaluatePiece(1, 0.5); // piece, normalized alpha
```

Aliases: `CubicNUBS<Dim>`, `QuinticNUBS<Dim>`, `SepticNUBS<Dim>`.
The runtime-order API is `nubs::NUBSTrajectory<Dim> trajectory(s)`.
Input durations must be finite and greater than `1e-8`. Construction rejects
cumulative knot times that are not representably increasing.

`prepareEvaluationCache()` prepares normalized local polynomial coefficients and
extraction maps. Repeated evaluation reuses them. New controls invalidate values;
unchanged durations allow extraction maps to be reused. Preparation and generation
require exclusive access to the trajectory object.

## Energy gradients

```cpp
double energy;
Eigen::MatrixXd grad_waypoints;
Eigen::VectorXd grad_durations;
trajectory.getEnergyAndGrad(energy, grad_waypoints, grad_durations);
```

The production path integrates energy exactly with `s` Gauss points per span and
uses endpoint jumps / the conserved Hamiltonian for the gradient. It does **not**
differentiate moving bases or solve a separate adjoint for this energy term.
The formulas apply with nonzero clamped endpoint derivatives.

For minimum jerk:

\[
E_{T_i}=-\|x_i'''\|^2+2x_i''\cdot x_i''''-2x_i'\cdot x_i^{(5)},
\qquad E_{q_i}=2(x_i^{(5)}-x_{i+1}^{(5)}).
\]

These identities apply to the exact minimum-control energy, not arbitrary
penalties or a different sampled approximation to the energy.

The former `getEnergyAndLocalADGrad`, dense analytic and finite-difference methods
remain independent validation paths. They are not the production default.

## General sampled objectives and backward propagation

`normalizedCoefficients()[i]` contains ascending powers of the polynomial on
`alpha in [0,1]`. Physical derivatives include `T_i^-r`. Fixed-order matrices have
`2s` rows; runtime-order matrices use `MaxP+1` rows, with only `getP()+1` active.

Accumulate all sample partials before calling `backward()` once:

```cpp
using Trajectory = nubs::QuinticNUBS<3>;
using Coeff = Trajectory::PolynomialCoefficients;
const int M = trajectory.getPieceNum();
std::vector<Coeff> partials(M, Coeff::Zero());
Eigen::VectorXd direct_times = Eigen::VectorXd::Zero(M);
double cost = 0.0;
const int samples = 16;
for (int i = 0; i < M; ++i) {
    const double h = trajectory.getDurations()(i);
    for (int j = 0; j <= samples; ++j) {
        const double alpha = double(j) / samples;
        const double w = ((j == 0 || j == samples) ? 0.5 : 1.0) / samples;
        const Eigen::Vector3d velocity = trajectory.evaluatePiece(i, alpha, 1);
        cost += h * w * velocity.squaredNorm();
        trajectory.addSampleGradient(i, alpha, 1, 2 * h * w * velocity,
                                     partials, direct_times);
        direct_times(i) += w * velocity.squaredNorm(); // integration measure
    }
}
trajectory.backward(partials, direct_times, grad_waypoints, grad_durations);
```

`addSampleGradient` handles physical derivative scaling at fixed normalized alpha.
The caller adds integration-measure derivatives, independent time costs and any
explicit absolute-time dependence. For a moving target at
`t=sum(T.head(i))+alpha*T_i`, that last derivative includes all preceding durations.

`backward()` first maps coefficient partials to control partials using cached local
extraction matrices, performs one reduced transpose solve, and reverses the local
extraction once per piece. Boundary multiplier terms include time-dependent
boundary controls. It does not materialize a global knot-by-duration Jacobian.
A generic gradient can be added to the separate analytic energy gradient.

## Fixed ratios and uniform times

```cpp
Eigen::VectorXd ratios(3);
ratios << 1, 1.5, 1;
trajectory.generateWithTotalDuration(waypoints, head, tail, ratios, 3.0, controls);
double grad_total;
trajectory.getEnergyAndFixedRatioGrad(energy, grad_waypoints, grad_total);
```

Ratios need not sum to one. The total-time gradient is the analytic contraction
`grad_durations.dot(durations)/total_duration`; no finite differences are used.
Fixed ratios restrict time-allocation freedom and are a different outer problem
from independently optimizing every duration.

`UniformQuinticNUBS<Dim>` (and cubic/septic variants) additionally caches the
constant uniform reduced factorization by segment count, per thread. Its generic
backward/reference paths lazily prepare the physical clamped system when needed.
Nonuniform calls on this specialization fall back to the general evaluator.

## Benchmarks and numerical scope

The default benchmark build includes `bench_compact`, `bench_block_thomas`
and `bench_direct`. The [historical full-LU comparison](research/velocity/FULL_LU.md)
uses a separate research target because it needs an earlier Git revision.
To redraw the five charts from the recorded batches, run
`make -C research/velocity full-lu-plot`.

```sh
./build/bin/bench_iteration 1000 > build/iteration.csv
./build/bin/bench_nonuniform_construction 1000 build/construction.csv
./build/bin/bench_gradient_propagation 1000 build/gradients.csv
./build/bin/compare_complete_gradient --check
taskset -c 0 ./build/bin/compare_complete_gradient 500 build/complete_gradient.csv
python3 scripts/plot_complete_gradient.py build/complete_gradient.csv build/complete_gradient.svg
```

`bench_iteration` separates warm-cache energy gradients from complete
`generate + energy + gradient` evaluations with changing durations. The same source
can be compiled against the previous revision for matched comparisons. It includes
first-use extraction-map preparation in each changing-duration iteration.

The `direct` columns of the older gradient benchmark still measure the independent
control-coordinate reference kernel; `full` now measures the endpoint-gradient
production path. They are different paths, not additive stages.

`compare_complete_gradient` measures a general objective with moving-target tracking,
velocity/acceleration penalties, a sphere obstacle penalty, exact control energy
and duration cost. Both solvers use identical sampling code in their native
polynomial coordinates, then their public backward methods. It separates prepared
backward, objective plus backward, and changing-input generation plus objective
plus backward. Uniform independent times and one shared total time are distinct
cases. This executable is built even when optional benchmarks are disabled because
its `--check` mode is a correctness test. This test uses the generic NUBS backward
path, which was slower than MINCO in these measurements. The block Thomas
results above use the public `BlockTrajectory` backend.

See [optimization and validation notes](docs/gradient_propagation_performance.md).
Historical CSV/SVG research artifacts remain under `docs/data` and `docs/images`;
they do not automatically describe the optimized implementation.

Very uneven durations can amplify roundoff. A small linear residual does not imply
small physical trajectory or gradient error. B-spline local support alone does not
certify collision avoidance. Tests retain MINCO, full-system LU, local reverse,
dense analytic and finite-difference comparisons rather than treating one solver
as an exact reference in every stress regime.

## Layout and license

- [Public entry point](include/NUBSTrajectory.hpp) exposes the general, compact, block and direct APIs.
- [Trajectory types](include/nubs/) implement interpolation, sampling and gradients.
- [Solvers](include/nubs/solver/) contain the general banded and clamped systems, compact LU and block Thomas.
- [Examples](examples/) compile with only the public library and Eigen.
- [Tests](tests/) cover numerical and API behavior. Shared test and benchmark fixtures live in `tests/support/`.
- [Benchmarks](benchmarks/) contain timing programs and data exporters. Comparison headers live in `include/gcopter` and `include/large_scale_traj_opt`.
- [Research](research/velocity/) contains derivations, high-precision comparisons and historical experiments. The standard build has no research dependency.
- [Documentation](docs/) holds published figures and data. [Scripts](scripts/) run validation and render figures.

MIT licensed. See [LICENSE](LICENSE). The formulation builds on classical spline
theory and [MINCO](https://github.com/ZJU-FAST-Lab/GCOPTER), with inspiration from
[SplineTrajectory](https://github.com/Bziyue/SplineTrajectory).
