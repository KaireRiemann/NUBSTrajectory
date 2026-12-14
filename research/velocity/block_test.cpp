#include "block_thomas.hpp"
#include "../../src/complete_objective.hpp"
#ifdef CHECK_SPLINE
#include <SplineTrajectory.hpp>
#endif

namespace
{
template <int S> void check()
{
    constexpr int B = S - 1;
    using Traj = experiment::BlockTrajectory<S>;
    Traj block;
    nubs::CompactTrajectory<S> band;
    nubs::NUBSTrajectoryT<3, S> original;
    experiment::BlockThomas<B> factors;
    double fwd = 0, adj = 0, coef = 0, point = 0, time = 0, fd = 0;
#ifdef CHECK_SPLINE
    using namespace SplineTrajectory;
    using Spline = std::conditional_t<S == 2, CubicSplineND<3>,
                                      std::conditional_t<S == 3, QuinticSplineND<3>, SepticSplineND<3>>>;
    Spline spline;
    double sc = 0, sq = 0, st = 0;
#endif
    for (int m = 1; m <= 35; m++)
        for (int pattern = 0; pattern < 3; pattern++)
        {
            const int n = m - 1;
            auto d = nubs_test::makeRandomProblem<3>(S, m, 4052 + m * 3 + pattern);
            auto &h = d.durations;
            if (pattern == 0)
                h.setConstant(1.25);
            if (pattern == 1)
                for (int i = 0; i < m; i++)
                    h(i) = i % 2 ? .25 : 2.5;
            Eigen::MatrixXd controls;
            original.generate(d.inner_points, d.head_state, d.tail_state, h, controls);
            const auto &a = original.A.reducedSystem();
            if (a.rows() != n)
                throw std::runtime_error("original dimension");
            factors.resize(n);
            Eigen::MatrixXd dense(n, n);
            for (int i = 0; i < n; i++)
            {
                std::array<double, 2 * B + 1> row{};
                for (int j = 0; j < n; j++)
                {
                    dense(i, j) = a.originalCoefficient(i, j);
                    if ((std::abs(i - j) <= B) != (dense(i, j) != 0))
                        throw std::runtime_error("unexpected sparsity");
                    if (std::abs(i - j) <= B)
                        row[j - i + B] = dense(i, j);
                }
                factors.setRow(i, row);
            }
            factors.factor();
            if (n)
            {
                Eigen::MatrixXd rhs = Eigen::MatrixXd::Random(n, 3);
                for (bool transpose : {false, true})
                {
                    std::vector<Eigen::RowVector3d> v(n);
                    for (int i = 0; i < n; i++)
                        v[i] = rhs.row(i);
                    if (transpose)
                        factors.transpose(v.data());
                    else
                        factors.solve(v.data());
                    Eigen::MatrixXd x(n, 3);
                    for (int i = 0; i < n; i++)
                        x.row(i) = v[i];
                    Eigen::MatrixXd matrix = dense;
                    if (transpose)
                        matrix.transposeInPlace();
                    double error = (matrix * x - rhs).norm() / (matrix.norm() * x.norm() + rhs.norm());
                    if (!std::isfinite(error) || error > 1e-13)
                        throw std::runtime_error("residual");
                    auto &worst = transpose ? adj : fwd;
                    worst = std::max(worst, error);
                }
            }
            auto generate = [&](auto &solver) {
                solver.generate(d.inner_points, d.head_state, d.tail_state, h);
                if (solver.usesFallback())
                    throw std::runtime_error("unexpected fallback");
            };
            generate(band);
            generate(block);
            const auto &poly = block.normalizedCoefficients();
            auto g = poly;
            for (int i = 0; i < m; i++)
            {
                coef = std::max(coef, scaledError(poly[i], band.normalizedCoefficients()[i]));
                g[i].setRandom();
            }
            Eigen::VectorXd direct = Eigen::VectorXd::Random(m), dt, rt;
            Eigen::MatrixXd dq, rq;
            band.backward(g, direct, rq, rt);
            block.backward(g, direct, dq, dt);
            point = std::max(point, scaledError(dq, rq));
            time = std::max(time, scaledError(dt, rt));
#ifdef CHECK_SPLINE
            BoundaryConditions<3> boundary;
            boundary.start_velocity = d.head_state.col(1);
            boundary.end_velocity = d.tail_state.col(1);
            if constexpr (S >= 3)
            {
                boundary.start_acceleration = d.head_state.col(2);
                boundary.end_acceleration = d.tail_state.col(2);
            }
            if constexpr (S == 4)
            {
                boundary.start_jerk = d.head_state.col(3);
                boundary.end_jerk = d.tail_state.col(3);
            }
            typename Spline::MatrixType q(m + 1, 3), dc(m * 2 * S, 3);
            q.row(0) = d.head_state.col(0).transpose();
            q.row(m) = d.tail_state.col(0).transpose();
            q.middleRows(1, n) = d.inner_points;
            spline.update(std::vector<double>(h.data(), h.data() + m), q, 0., boundary);
            const auto &physical = spline.getTrajectory().getCoefficients();
            Eigen::VectorXd partial = direct;
            for (int i = 0; i < m; i++)
            {
                double power = 1;
                for (int k = 0; k < 2 * S; k++, power *= h(i))
                {
                    int r = 2 * S * i + k;
                    dc.row(r) = power * g[i].row(k);
                    partial(i) += k * physical.row(r).dot(dc.row(r)) / h(i);
                    sc = std::max(sc, scaledError(power * physical.row(r), poly[i].row(k)));
                }
            }
            auto grad = spline.propagateGrad(dc, partial);
            sq = std::max(sq, scaledError(dq, grad.inner_points));
            st = std::max(st, scaledError(dt, grad.times));
#endif
        }
    for (int m : {1, 2, 6, 7})
    {
        auto d = problem<S>(m, Timing::Nonuniform, 3.);
        auto eq = problem<S>(m, Timing::UniformTotal, 1.);
        Evaluator<S, true, false, Traj> independent(d, Timing::Nonuniform);
        Evaluator<S, true, true, Traj> total(eq, Timing::UniformTotal);
        for (double w : {0., 1e-3})
            fd = std::max({fd, finiteDifference(independent, d, 8, w, true, true),
                           finiteDifference(total, eq, 8, w, true, true)});
    }
    std::cout << S << ',' << fwd << ',' << adj << ',' << coef << ',' << point << ',' << time << ',' << fd;
#ifdef CHECK_SPLINE
    std::cout << ',' << sc << ',' << sq << ',' << st << std::endl;
    if (std::max({sc, sq, st}) > 1e-6)
        throw std::runtime_error("SplineTrajectory mismatch");
#else
    std::cout << std::endl;
#endif
    if (std::max({coef, point, time}) > 1e-7)
        throw std::runtime_error("band mismatch");
}
} // namespace
int main()
{
    std::cout << std::setprecision(10) << "s,normal_residual,transpose_residual,coeff,q,t,fd";
#ifdef CHECK_SPLINE
    std::cout << ",spline_coeff,spline_q,spline_t";
#endif
    std::cout << std::endl;
    check<2>();
    check<3>();
    check<4>();
}
