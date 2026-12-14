#ifndef NUBS_POLYNOMIAL_CACHE_HPP
#define NUBS_POLYNOMIAL_CACHE_HPP

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace nubs
{

// Local power basis on alpha in [0,1]. Knot offsets are short sums of durations,
// never differences between large absolute timestamps. The extraction reverse
// is performed once per piece, after all sampled costs have been accumulated.
template <int Dim, int MaxP>
class PolynomialCache
{
public:
    using Coefficients = Eigen::Matrix<double, MaxP + 1, Dim>;
    using Extraction = Eigen::Matrix<double, MaxP + 1, MaxP + 1>;
    using Vector = Eigen::Matrix<double, Dim, 1>;

private:
    using Polynomial = std::array<double, MaxP + 1>;
    using Level = std::array<Polynomial, MaxP + 1>;
    using History = std::array<Level, MaxP + 1>;
    using Knots = std::array<double, 2 * MaxP + 1>;
    std::vector<Coefficients> coefficients_;
    std::vector<Extraction> extraction_;
    Eigen::VectorXd extraction_times_;
    int extraction_degree_ = -1;
    bool valid_ = false;

    static Knots localKnots(const Eigen::VectorXd &times, int piece, int p)
    {
        Knots z{};
        const int count = static_cast<int>(times.size());
        for (int j = 0; j <= 2 * p; ++j)
        {
            const int breakpoint = std::clamp(piece + j - p, 0, count);
            for (int k = piece; k < breakpoint; ++k) z[j] += times(k);
            for (int k = breakpoint; k < piece; ++k) z[j] -= times(k);
        }
        return z;
    }

    static History basisHistory(const Knots &z, double h, int p)
    {
        History history{};
        history[0][p][0] = 1.0;
        for (int d = 1; d <= p; ++d)
        {
            for (int j = p - d; j <= p; ++j)
            {
                if (j > p - d)
                {
                    const double denominator = z[j + d] - z[j];
                    const double a = -z[j] / denominator, b = h / denominator;
                    for (int k = 0; k <= d; ++k)
                    {
                        history[d][j][k] += a * history[d - 1][j][k];
                        if (k) history[d][j][k] += b * history[d - 1][j][k - 1];
                    }
                }
                if (j < p)
                {
                    const double denominator = z[j + d + 1] - z[j + 1];
                    const double a = z[j + d + 1] / denominator, b = -h / denominator;
                    for (int k = 0; k <= d; ++k)
                    {
                        history[d][j][k] += a * history[d - 1][j + 1][k];
                        if (k) history[d][j][k] += b * history[d - 1][j + 1][k - 1];
                    }
                }
            }
        }
        return history;
    }

public:
    void invalidate() { valid_ = false; }
    bool valid() const { return valid_; }
    const std::vector<Coefficients> &coefficients() const { return coefficients_; }

    template <typename Matrix>
    void prepare(const Eigen::VectorXd &times, const Matrix &controls, int p)
    {
        if (valid_) return;
        if (times.size() == 0) throw std::logic_error("NUBS: generate a trajectory first");
        coefficients_.resize(times.size());
        extraction_.resize(times.size());
        const bool reuse_maps = extraction_degree_ == p && extraction_times_.size() == times.size() &&
                                (extraction_times_.array() == times.array()).all();
        for (int i = 0; i < times.size(); ++i)
        {
            auto &map = extraction_[i];
            if (!reuse_maps)
            {
                const History history = basisHistory(localKnots(times, i, p), times(i), p);
                map.setZero();
                for (int j = 0; j <= p; ++j)
                    for (int k = 0; k <= p; ++k) map(k, j) = history[p][j][k];
            }
            coefficients_[i].setZero();
            coefficients_[i].topRows(p + 1).noalias() =
                map.topLeftCorner(p + 1, p + 1) * controls.middleRows(i, p + 1);
        }
        extraction_times_ = times;
        extraction_degree_ = p;
        valid_ = true;
    }

    static double fallingFactorial(int k, int derivative)
    {
        double value = 1.0;
        for (int j = 0; j < derivative; ++j) value *= k - j;
        return value;
    }

    Vector evaluate(int piece, double alpha, int derivative, int p, double h) const
    {
        Vector result = Vector::Zero();
        if (derivative > p) return result;
        for (int k = p; k >= derivative; --k)
            result = alpha * result + fallingFactorial(k, derivative) *
                     coefficients_[piece].row(k).transpose();
        double scale = 1.0;
        for (int r = 0; r < derivative; ++r) scale /= h;
        return result * scale;
    }

    std::array<Vector, MaxP + 1> evaluateAll(int piece, double alpha, int p, double h) const
    {
        std::array<Vector, MaxP + 1> values;
        for (auto &value : values) value.setZero();
        for (int k = p; k >= 0; --k)
        {
            for (int r = p; r >= 1; --r)
                values[r] = alpha * values[r] + r * values[r - 1];
            values[0] = alpha * values[0] + coefficients_[piece].row(k).transpose();
        }
        double scale = 1.0;
        for (int r = 1; r <= p; ++r) { scale /= h; values[r] *= scale; }
        return values;
    }

    static void addStateSeed(Coefficients &seed, double alpha, int derivative,
                             int p, double h, const Vector &gradient)
    {
        if (derivative > p) return;
        double scale = 1.0;
        for (int r = 0; r < derivative; ++r) scale /= h;
        double power = 1.0;
        for (int k = derivative; k <= p; ++k)
        {
            seed.row(k) += (scale * fallingFactorial(k, derivative) * power) * gradient.transpose();
            power *= alpha;
        }
    }

    template <typename Matrix>
    void accumulateControlGradient(int piece, int p, const Coefficients &seed,
                                   Matrix &gradient) const
    {
        gradient.middleRows(piece, p + 1).noalias() +=
            extraction_[piece].topLeftCorner(p + 1, p + 1).transpose() * seed.topRows(p + 1);
    }

    template <typename Matrix>
    void accumulateTimeGradient(int piece, int p, const Eigen::VectorXd &times,
                                const Matrix &controls, const Coefficients &seed,
                                Eigen::VectorXd &gradient) const
    {
        const double h = times(piece);
        const Knots z = localKnots(times, piece, p);
        const History history = basisHistory(z, h, p);
        History adjoint{};
        Knots knot_adjoint{};
        double h_adjoint = 0.0;
        for (int j = 0; j <= p; ++j)
            for (int k = 0; k <= p; ++k)
                adjoint[p][j][k] = seed.row(k).dot(controls.row(piece + j));
        for (int d = p; d >= 1; --d)
        {
            for (int j = p - d; j <= p; ++j)
            {
                if (j > p - d)
                {
                    const double denominator = z[j + d] - z[j];
                    const double a = -z[j] / denominator, b = h / denominator;
                    double ga = 0.0, gb = 0.0;
                    for (int k = 0; k <= d; ++k)
                    {
                        const double g = adjoint[d][j][k];
                        ga += g * history[d - 1][j][k];
                        adjoint[d - 1][j][k] += a * g;
                        if (k)
                        {
                            gb += g * history[d - 1][j][k - 1];
                            adjoint[d - 1][j][k - 1] += b * g;
                        }
                    }
                    const double gd = -(ga * a + gb * b) / denominator;
                    knot_adjoint[j] -= ga / denominator + gd;
                    knot_adjoint[j + d] += gd;
                    h_adjoint += gb / denominator;
                }
                if (j < p)
                {
                    const double denominator = z[j + d + 1] - z[j + 1];
                    const double a = z[j + d + 1] / denominator, b = -h / denominator;
                    double ga = 0.0, gb = 0.0;
                    for (int k = 0; k <= d; ++k)
                    {
                        const double g = adjoint[d][j][k];
                        ga += g * history[d - 1][j + 1][k];
                        adjoint[d - 1][j + 1][k] += a * g;
                        if (k)
                        {
                            gb += g * history[d - 1][j + 1][k - 1];
                            adjoint[d - 1][j + 1][k - 1] += b * g;
                        }
                    }
                    const double gd = -(ga * a + gb * b) / denominator;
                    knot_adjoint[j + d + 1] += ga / denominator + gd;
                    knot_adjoint[j + 1] -= gd;
                    h_adjoint -= gb / denominator;
                }
            }
        }
        // Reverse the local knot prefix sums with range additions and one scan.
        const int first = std::max(0, piece - p);
        const int last = std::min(static_cast<int>(times.size()), piece + p);
        std::array<double, 2 * MaxP + 2> differences{};
        for (int j = 0; j <= 2 * p; ++j)
        {
            const int breakpoint = std::clamp(piece + j - p, 0, static_cast<int>(times.size()));
            if (breakpoint < piece)
            {
                differences[breakpoint - first] -= knot_adjoint[j];
                differences[piece - first] += knot_adjoint[j];
            }
            else
            {
                differences[piece - first] += knot_adjoint[j];
                differences[breakpoint - first] -= knot_adjoint[j];
            }
        }
        double running = 0.0;
        for (int k = first; k < last; ++k)
        {
            running += differences[k - first];
            gradient(k) += running;
        }
        gradient(piece) += h_adjoint;
    }
};
}
#endif
