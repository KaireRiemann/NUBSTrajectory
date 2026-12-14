#pragma once
#include "NUBSTrajectory.hpp"
#include "gcopter/minco.hpp"
#include "nubs/pva_grid.hpp"
#include "tools/optimization_test_cases.hpp"

#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <type_traits>

namespace
{
using Vec = Eigen::Vector3d;
enum class Timing
{
    Nonuniform,
    EqualIndependent,
    UniformTotal
};
inline const char *name(Timing mode)
{
    if (mode == Timing::Nonuniform)
        return "nonuniform_independent";
    if (mode == Timing::EqualIndependent)
        return "equal_independent";
    return "uniform_total";
}

template <class State> static double loss(double t, const State &x, Eigen::Matrix3d &g, double &ft)
{
    const Vec target(std::sin(t), std::cos(0.3 * t), 0.1 * t);
    const Vec target_rate(std::cos(t), -0.3 * std::sin(0.3 * t), 0.1);
    const Vec error = x.row(0).transpose() - target;
    double local = error.squaredNorm() + 0.05 * x.row(1).squaredNorm() + 0.002 * x.row(2).squaredNorm();
    g.row(0) = 2 * error.transpose();
    g.row(1) = 0.1 * x.row(1);
    g.row(2) = 0.004 * x.row(2);
    for (int r = 1; r <= 2; ++r)
    {
        const double violation = x.row(r).squaredNorm() - (r == 1 ? 4.0 : 9.0);
        const double rho = r == 1 ? 0.002 : 0.00002;
        if (violation > 0)
        {
            local += rho * violation * violation * violation;
            g.row(r) += 6 * rho * violation * violation * x.row(r);
        }
    }
    const Vec offset = x.row(0).transpose() - Vec(0.5, 0.5, 0.5);
    const double collision = 1.0 - offset.squaredNorm();
    if (collision > 0)
    {
        local += 0.3 * collision * collision * collision;
        g.row(0) -= 1.8 * collision * collision * offset.transpose();
    }
    ft = -2 * error.dot(target_rate);
    return local;
}

// Keep one compiled implementation per order across all timed backends.
template <int S>
EIGEN_DONT_INLINE void gridContribution(const nubs::PvaGrid<S> &grid, const Eigen::Matrix<double, 2 * S, 3> &a,
                                        double start, double h, double &value,
                                        Eigen::Matrix<double, 2 * S, 3> &da, double &dh, double &dstart)
{
    grid.accumulate(a, start, h, loss<Eigen::Matrix3d>, value, da, dh, dstart);
}

// Both implementations use the same polynomial sampling and objective code.
// Only their native coordinates and public construction/backward paths differ.
template <int S, bool IsNubs, bool Uniform = false, class Backend = void> struct Evaluator
{
    static constexpr int K = 2 * S;
    using Coeff = Eigen::Matrix<double, K, 3>;
    using Nubs = std::conditional_t<Uniform, nubs::UniformNUBSTrajectoryT<3, S>, nubs::NUBSTrajectoryT<3, S>>;
    using Minco = std::conditional_t<S == 2, minco::MINCO_S2NU,
                                     std::conditional_t<S == 3, minco::MINCO_S3NU, minco::MINCO_S4NU>>;
    static constexpr bool compact = !std::is_void_v<Backend>;
    std::conditional_t<compact, Backend, std::conditional_t<IsNubs, Nubs, Minco>> solver;
    std::vector<Coeff> partials;
    const std::vector<Coeff> *normalized = nullptr;
    Eigen::MatrixX3d coeff_partials;
    Eigen::MatrixXd controls, points, energy_points;
    Eigen::Matrix3Xd minco_points;
    Eigen::VectorXd times, direct, gradient, explicit_time, energy_times;
    Eigen::MatrixXd head, tail;
    Timing mode;
    double value = 0.0, total_gradient = 0.0;

    Evaluator(const nubs_test::ProblemData<3> &data, Timing timing)
        : head(data.head_state), tail(data.tail_state), mode(timing)
    {
        if constexpr (!IsNubs)
            solver.setConditions(head, tail, data.durations.size());
        generate(data.inner_points, data.durations);
    }

    void generate(const Eigen::MatrixXd &q, const Eigen::VectorXd &durations)
    {
        times = durations;
        if constexpr (IsNubs)
        {
            if constexpr (compact)
            {
                if constexpr (Uniform)
                    solver.generateUniform(q, head, tail, times.sum());
                else
                    solver.generate(q, head, tail, times);
            }
            else if constexpr (Uniform)
                solver.generateUniform(q, head, tail, times.sum(), controls);
            else
                solver.generate(q, head, tail, times, controls);
        }
        else
            solver.setParameters(q.transpose(), times);
    }

    template <int R> auto basis(double alpha, double h) const
    {
        Eigen::Matrix<double, R + 2, K> b = Eigen::Matrix<double, R + 2, K>::Zero();
        const double z = IsNubs ? alpha : alpha * h;
        double scale = 1.0;
        for (int r = 0; r <= R + 1; ++r)
        {
            double power = 1.0;
            for (int k = r; k < K; ++k)
            {
                double factor = 1.0;
                for (int j = 0; j < r; ++j)
                    factor *= k - j;
                b(r, k) = factor * power * scale;
                power *= z;
            }
            if constexpr (IsNubs)
                scale /= h;
        }
        return b;
    }

    template <int R> auto states(int i, const Eigen::Matrix<double, R + 2, K> &b) const
    {
        Eigen::Matrix<double, R + 2, 3> result;
        if constexpr (IsNubs)
            result.noalias() = b * (*normalized)[i];
        else
            result.noalias() = b * solver.getCoeffs().template middleRows<K>(K * i);
        return result;
    }

    template <int R>
    void seed(int i, double alpha, const Eigen::Matrix<double, R + 2, K> &b,
              const Eigen::Matrix<double, R + 2, 3> &x, const Eigen::Matrix<double, R + 1, 3> &g)
    {
        if constexpr (IsNubs)
            partials[i].noalias() += b.template topRows<R + 1>().transpose() * g;
        else
            coeff_partials.template middleRows<K>(K * i).noalias() +=
                b.template topRows<R + 1>().transpose() * g;
        for (int r = 0; r <= R; ++r)
        {
            if constexpr (IsNubs)
                direct(i) -= r * g.row(r).dot(x.row(r)) / times(i);
            else
                direct(i) += alpha * g.row(r).dot(x.row(r + 1));
        }
    }

    nubs::PvaGrid<S> grid;
    bool joinKnots = false;
    void sampleSpan(int i, int samples, double start, const Coeff &a, Coeff &da)
    {
        const double h = times(i);
        if (!joinKnots)
        {
            gridContribution(grid, a, start, h, value, da, direct(i), explicit_time(i));
            return;
        }
        // Endpoints use the same combined weights as DirectTrajectory.
        Eigen::Matrix3d x, g;
        x.row(0) = a.row(0);
        x.row(1) = a.row(1) / h;
        x.row(2) = (2 / (h * h)) * a.row(2);
        double ft;
        const double local = loss(start, x, g, ft);
        const double w = 0.5 / samples;
        const double measure = w * (h + (i ? times(i - 1) : 0.));
        value += measure * local;
        explicit_time(i) += measure * ft;
        if (i)
            direct(i - 1) += w * local;
        g *= measure;
        direct(i) += w * local - (g.row(1).dot(x.row(1)) + 2 * g.row(2).dot(x.row(2))) / h;
        da.row(0) += g.row(0);
        da.row(1) += g.row(1) / h;
        da.row(2) += (2 / (h * h)) * g.row(2);
        grid.accumulate(a, start, h, loss<Eigen::Matrix3d>, value, da, direct(i), explicit_time(i), true,
                        i + 1 < times.size());
    }

    void sampleGrid(int samples)
    {
        grid.reset(samples);
        double start = 0;
        for (int i = 0; i < times.size(); ++i)
        {
            const double h = times(i);
            if constexpr (IsNubs)
            {
                sampleSpan(i, samples, start, (*normalized)[i], partials[i]);
            }
            else
            {
                // Transform MINCO's physical coefficients to the same grid,
                // then apply the exact pullback to its native coordinates.
                const auto c = solver.getCoeffs().template middleRows<K>(K * i);
                Coeff a, da = Coeff::Zero();
                double power = 1;
                for (int k = 0; k < K; k++, power *= h)
                    a.row(k) = power * c.row(k);
                sampleSpan(i, samples, start, a, da);
                power = 1;
                double scale = 0;
                for (int k = 0; k < K; k++, power *= h)
                {
                    scale += k * da.row(k).dot(a.row(k));
                    coeff_partials.row(K * i + k) += power * da.row(k);
                }
                direct(i) += scale / h;
            }
            start += h;
        }
    }

    void objective(int samples, double energy_weight = 1e-3, bool native_energy = true,
                   bool cached_grid = false)
    {
        const int m = times.size();
        if constexpr (IsNubs)
        {
            normalized = &solver.normalizedCoefficients();
            partials.assign(m, Coeff::Zero());
        }
        else
            coeff_partials.setZero(K * m, 3);
        direct.setZero(m);
        explicit_time.setZero(m);
        value = 0.03 * times.sum();
        direct.array() += 0.03;
        energy_points.setZero(m - 1, 3);
        energy_times.setZero(m);
        if (native_energy && energy_weight != 0)
        {
            double energy = 0;
            if constexpr (IsNubs)
            {
                solver.getEnergyAndEndpointGrad(energy, energy_points, energy_times);
                energy_points *= energy_weight;
                energy_times *= energy_weight;
            }
            else
            {
                solver.getEnergy(energy);
                solver.getEnergyPartialGradByCoeffs(coeff_partials);
                solver.getEnergyPartialGradByTimes(direct);
                coeff_partials *= energy_weight;
                direct *= energy_weight;
                direct.array() += 0.03;
            }
            value += energy_weight * energy;
        }
        static constexpr double nodes[3][4] = {
            {-0.5773502691896258, 0.5773502691896258, 0, 0},
            {-0.7745966692414834, 0, 0.7745966692414834, 0},
            {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526}};
        static constexpr double weights[3][4] = {
            {1, 1, 0, 0},
            {5.0 / 9, 8.0 / 9, 5.0 / 9, 0},
            {0.3478548451374539, 0.6521451548625461, 0.6521451548625461, 0.3478548451374539}};
        if (cached_grid && native_energy)
            sampleGrid(samples);
        double start = 0.0;
        for (int i = 0; !(cached_grid && native_energy) && i < m; ++i)
        {
            // Independent exact Gauss path used by --check. Timings use each
            // implementation's production energy API instead.
            for (int j = 0; !native_energy && j < S; ++j)
            {
                const double alpha = 0.5 * (nodes[S - 2][j] + 1.0);
                const double weight = energy_weight * 0.5 * weights[S - 2][j];
                const auto b = basis<S>(alpha, times(i));
                const auto x = states<S>(i, b);
                const double local = x.row(S).squaredNorm();
                value += times(i) * weight * local;
                direct(i) += weight * local;
                Eigen::Matrix<double, S + 1, 3> g = Eigen::Matrix<double, S + 1, 3>::Zero();
                g.row(S) = 2 * times(i) * weight * x.row(S);
                seed<S>(i, alpha, b, x, g);
            }
            for (int j = 0; j <= samples; ++j)
            {
                const double alpha = double(j) / samples;
                const double weight = (j == 0 || j == samples ? 0.5 : 1.0) / samples;
                const double measure = times(i) * weight;
                const double t = start + alpha * times(i);
                const auto b = basis<2>(alpha, times(i));
                const auto x = states<2>(i, b);
                Eigen::Matrix3d g;
                double ft;
                const double local = loss(t, x, g, ft);
                value += measure * local;
                direct(i) += weight * local;
                g *= measure;
                seed<2>(i, alpha, b, x, g);
                ft *= measure;
                explicit_time(i) += ft;
                direct(i) += alpha * ft;
            }
            start += times(i);
        }
        // Absolute-time targets depend on all preceding durations. A suffix
        // scan handles these terms in O(M), not a quadratic per-sample loop.
        double suffix = 0.0;
        for (int i = m - 1; i >= 0; --i)
        {
            direct(i) += suffix;
            suffix += explicit_time(i);
        }
    }

    void backward()
    {
        if constexpr (IsNubs)
        {
            if constexpr (Uniform && compact)
            {
                solver.backwardUniform(partials, direct, points, total_gradient);
                points += energy_points;
                total_gradient += energy_times.mean();
                return;
            }
            solver.backward(partials, direct, points, gradient);
            points += energy_points;
            gradient += energy_times;
        }
        else
        {
            solver.propogateGrad(coeff_partials, direct, minco_points, gradient);
            points = minco_points.transpose();
        }
        total_gradient = mode == Timing::UniformTotal ? gradient.mean() : 0.0;
    }
    double checksum() const { return value + points.sum() + gradient.sum() + total_gradient; }
};

inline double scaledError(const Eigen::MatrixXd &a, const Eigen::MatrixXd &b)
{
    if (a.size() == 0)
        return 0;
    if (!a.allFinite() || !b.allFinite())
        throw std::runtime_error("nonfinite gradient");
    return ((a - b).array().abs() / a.array().abs().max(b.array().abs()).max(1.0)).maxCoeff();
}
inline double absError(const Eigen::MatrixXd &a, const Eigen::MatrixXd &b)
{
    return a.size() ? (a - b).cwiseAbs().maxCoeff() : 0.0;
}

template <int S> auto problem(int pieces, Timing mode, double ratio)
{
    auto data = nubs_test::makeRandomProblem<3>(S, pieces, 619 + 100 * S + pieces);
    if (mode == Timing::Nonuniform)
    {
        for (int i = 0; i < pieces; ++i)
            data.durations(i) =
                std::pow(ratio, pieces > 1 ? double((i * (pieces - 1)) % pieces) / (pieces - 1) : 0.0);
        data.durations *= 1.2 * pieces / data.durations.sum();
    }
    else
        data.durations.setConstant(1.2);
    return data;
}

template <typename Eval>
double finiteDifference(Eval &eval, const nubs_test::ProblemData<3> &data, int samples, double energy_weight,
                        bool native_energy, bool cached_grid = false)
{
    eval.objective(samples, energy_weight, native_energy, cached_grid);
    eval.backward();
    const Eigen::MatrixXd gq = eval.points;
    const Eigen::VectorXd gt = eval.gradient;
    const double total = eval.total_gradient;
    double worst = 0;
    auto check = [&](double analytic, double numeric) {
        const double error =
            std::abs(analytic - numeric) / std::max({1.0, std::abs(analytic), std::abs(numeric)});
        if (!std::isfinite(error) || error > 3e-5)
            throw std::runtime_error("finite difference mismatch: analytic=" + std::to_string(analytic) +
                                     ", numeric=" + std::to_string(numeric));
        worst = std::max(worst, error);
    };
    auto cost = [&](const Eigen::MatrixXd &q, const Eigen::VectorXd &t) {
        eval.generate(q, t);
        eval.objective(samples, energy_weight, native_energy, cached_grid);
        return eval.value;
    };
    for (int j = 0; j < data.inner_points.size(); ++j)
    {
        auto plus = data.inner_points, minus = plus;
        const double h = 2e-5 * std::max(1.0, std::abs(plus.data()[j]));
        plus.data()[j] += h;
        minus.data()[j] -= h;
        check(gq.data()[j], (cost(plus, data.durations) - cost(minus, data.durations)) / (2 * h));
    }
    if (eval.mode == Timing::UniformTotal)
    {
        const double h = 2e-5 * data.durations.sum();
        const Eigen::VectorXd plus = data.durations.array() + h / data.durations.size();
        const Eigen::VectorXd minus = data.durations.array() - h / data.durations.size();
        check(total, (cost(data.inner_points, plus) - cost(data.inner_points, minus)) / (2 * h));
    }
    else
        for (int j = 0; j < data.durations.size(); ++j)
        {
            auto plus = data.durations, minus = plus;
            const double h = 2e-5 * plus(j);
            plus(j) += h;
            minus(j) -= h;
            check(gt(j), (cost(data.inner_points, plus) - cost(data.inner_points, minus)) / (2 * h));
        }
    eval.generate(data.inner_points, data.durations);
    return worst;
}

} // namespace
