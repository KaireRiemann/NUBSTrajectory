// All three solvers run in one process, with native coordinates for each phase.
#include "block_thomas.hpp"
#include "gcopter/minco.hpp"
#include "legacy/NUBSTrajectory.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>
#include <type_traits>

namespace
{
using Clock = std::chrono::steady_clock;
using Matrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXd;

template <class X, class Y> double err(const X &x, const Y &y)
{
    if (!x.allFinite() || !y.allFinite())
        throw std::runtime_error("nonfinite result");
    return ((x - y).array().abs() / x.array().abs().max(y.array().abs()).max(1.)).maxCoeff();
}
template <int S> void compare(int m, bool uniform, int budget)
{
    constexpr int K = 2 * S, P = K - 1;
    using Minco = std::conditional_t<S == 3, minco::MINCO_S3NU, minco::MINCO_S4NU>;
    using Block = experiment::BlockTrajectory<S>;
    legacy_nubs::NUBSTrajectoryT<3, S> old;
    Block block;
    Minco minco;
    std::mt19937 gen(20261214u + 10000 * S + m);
    std::uniform_real_distribution<double> draw(-1., 1.);
    auto random = [&]() { return draw(gen); };
    Matrix head = Matrix::NullaryExpr(3, S, random), tail = Matrix::NullaryExpr(3, S, random), controls;
    minco.setConditions(head, tail, m);
    using MincoPoints = std::conditional_t<S == 3, Eigen::Matrix3Xd, Matrix>;
    struct Input
    {
        Matrix q;
        MincoPoints qt;
        Vector h;
    };
    std::array<Input, 5> data;
    Vector base = Vector::Ones(m);
    if (!uniform)
    {
        for (int i = 0; i < m; i++)
            base(i) = std::pow(10., random() * .5);
        base(0) = 1 / std::sqrt(10.);
        base(m - 1) = std::sqrt(10.);
        base *= m / base.sum();
    }
    const Matrix q0 = Matrix::NullaryExpr(m - 1, 3, random);
    for (int j = 0; j < 5; j++)
    {
        auto &input = data[j];
        input.q = q0 + Matrix::NullaryExpr(m - 1, 3, random) * .01;
        input.qt = input.q.transpose();
        input.h = base;
        for (int i = 0; i < m; i++)
            input.h(i) *= 1 + .001 * (uniform || i == 0 || i == m - 1 ? j : (i + j) % 5);
    }
    // A common linear functional of normalized polynomial coefficients and h.
    // Convert partials to each native representation BEFORE timing backward.
    typename Block::Blocks g(m);
    for (auto &a : g)
        a = std::decay_t<decltype(a)>::NullaryExpr(random);
    const Vector direct = Vector::NullaryExpr(m, random);
    Matrix oldSeed, qp, qo;
    Eigen::MatrixX3d mincoSeed;
    Eigen::Matrix3Xd qm;
    Vector oldTime, mincoTime, tp, to, tm;
    double hp = 0, ho = 0, hm = 0;
    auto generate = [&](int id, int j) {
        const Input &in = data[j];
        if (id == 0)
            block.generate(in.q, head, tail, in.h);
        else if (id == 1)
            old.generate(in.q, head, tail, in.h, controls);
        else
            minco.setParameters(in.qt, in.h);
    };
    auto backward = [&](int id, bool total) {
        if (id == 0)
        {
            if (total)
                block.backwardUniform(g, direct, qp, hp);
            else
                block.backward(g, direct, qp, tp);
        }
        else if (id == 1)
        {
            old.propagateEnergyGradDerivativeControl(oldSeed, oldTime, qo, to);
            if (total)
                ho = to.mean();
        }
        else
        {
            minco.propogateGrad(mincoSeed, mincoTime, qm, tm);
            if (total)
                hm = tm.mean();
        }
    };
    double ce = 0, qe = 0, te = 0, he = 0;
    auto validate = [&](int j) {
        for (int id = 0; id < 3; id++)
            generate(id, j);
        const auto &in = data[j];
        if (block.usesFallback() || block.reducedRows() != m - 1 || old.A.rows() != m + P ||
            old.A.lowerBandwidth() != P || minco.getCoeffs().rows() != m * K)
            throw std::runtime_error("unexpected system size or fallback");
        const Vector &h = in.h;
        nubs::PolynomialCache<3, P> cache;
        cache.prepare(h, controls, P);
        oldSeed.setZero(m + P, 3);
        oldTime = direct;
        mincoSeed.resize(m * K, 3);
        mincoTime = direct;
        for (int i = 0; i < m; i++)
        {
            const auto &a = block.normalizedCoefficients()[i];
            ce = std::max(ce, err(a, cache.coefficients()[i]));
            cache.accumulateControlGradient(i, P, g[i], oldSeed);
            cache.accumulateTimeGradient(i, P, h, controls, g[i], oldTime);
            double power = 1;
            for (int k = 0; k < K; k++, power *= h(i))
            {
                const int row = i * K + k;
                auto c = minco.getCoeffs().row(row);
                ce = std::max(ce, err(a.row(k), power * c));
                mincoSeed.row(row) = power * g[i].row(k);
                mincoTime(i) += k * c.dot(mincoSeed.row(row)) / h(i);
            }
        }
        for (int id = 0; id < 3; id++)
            backward(id, false);
        qe = std::max({qe, err(qp, qo), err(qp, qm.transpose())});
        te = std::max({te, err(tp, to), err(tp, tm)});
        if (uniform)
        {
            block.generateUniform(in.q, head, tail, h.sum());
            for (int id = 0; id < 3; id++)
                backward(id, true);
            qe = std::max({qe, err(qp, qo), err(qp, qm.transpose())});
            for (double hgrad : {ho, hm, tp.mean()})
            {
                if (!std::isfinite(hgrad + hp))
                    throw std::runtime_error("invalid total gradient");
                he = std::max(he, std::abs(hp - hgrad) / std::max({1., std::abs(hp), std::abs(hgrad)}));
            }
        }
        if (std::max({ce, qe, te, he}) > 1e-5)
        {
            std::cerr << S << " " << m << " " << uniform << " errors " << ce << " " << qe << " " << te << " "
                      << he << std::endl;
            throw std::runtime_error("different trajectories or gradients");
        }
    };
    for (int j = 0; j < 5; j++)
        validate(j);
    // All five inputs have been checked. Warm buffers and reuse the same
    // trajectory at the backward timing point, including nonzero boundaries.
    for (int phase = 0; phase < (uniform ? 3 : 2); phase++)
    {
        if (phase == 1)
        {
            validate(4);
            generate(0, 4); // Keep all h independent even when their values coincide.
        }
        if (phase == 2)
            block.generateUniform(data[4].q, head, tail, data[4].h.sum());
        const int repeats = std::max(3, std::min(3000, budget / m));
        auto run = [&](int id) {
            const auto start = Clock::now();
            for (int j = 0; j < repeats; j++)
            {
                if (phase == 0)
                    generate(id, j % 5);
                else
                    backward(id, phase == 2);
                asm volatile("" ::: "memory");
            }
            return std::chrono::duration<double, std::micro>(Clock::now() - start).count() / repeats;
        };
        for (int trial = 0; trial < 9; trial++)
        {
            double t[3];
            for (int k = 0; k < 3; k++)
            {
                const int id = (trial + k + S) % 3;
                t[id] = run(id);
            }
            std::cout << S << ',' << m << ',' << (uniform ? "uniform" : "nonuniform") << ','
                      << (phase == 0   ? "construct"
                          : phase == 1 ? "backward"
                                       : "total")
                      << ',' << trial + 1 << ',' << repeats << ',' << m - 1 << ',' << old.A.rows() << ','
                      << minco.getCoeffs().rows() << ',' << t[0] << ',' << t[1] << ',' << t[2] << ',' << ce
                      << ',' << qe << ',' << te << ',' << he << '\n';
        }
    }
}
} // namespace
int main(int argc, char **argv)
{
    const int budget = argc > 1 ? std::atoi(argv[1]) : 10000;
    std::cout << std::setprecision(12)
              << "s,pieces,mesh,stage,batch,repeats,block_rows,lu_rows,minco_rows,block_us,lu_us,minco_us,"
                 "coeff_error,q_error,h_error,total_error\n";
    for (int m : {2, 4, 8, 16, 32, 64, 128, 256, 512, 1000, 2000, 3000, 4000, 5000})
        for (bool uniform : {true, false})
        {
            compare<3>(m, uniform, budget);
            compare<4>(m, uniform, budget);
        }
}
