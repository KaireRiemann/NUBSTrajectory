// The umbrella header and Eigen are sufficient for construction and the adjoint.
#include <NUBSTrajectory.hpp>
#include <iostream>

int main()
{
    using Trajectory = nubs::BlockTrajectory<3>; // Minimum jerk, 2x2 interior blocks
    Trajectory trajectory;
    Eigen::MatrixXd head = Eigen::MatrixXd::Zero(3, 3), tail = head;
    tail(0, 0) = 4.0;
    Eigen::MatrixXd q(3, 3);
    q << 1., 0.3, 0., 2., -0.2, 0., 3., 0.1, 0.;
    Eigen::VectorXd h(4);
    h << 0.8, 1.2, 1.0, 0.9;
    trajectory.generate(q, head, tail, h);

    // J = 0.5 * ||x_0(0.5)||^2 + sum(h) in normalized segment coordinates.
    const auto &a = trajectory.normalizedCoefficients();
    Eigen::Vector3d midpoint = Eigen::Vector3d::Zero();
    double power = 1.;
    for (int k = 0; k < a.front().rows(); ++k, power *= 0.5)
        midpoint += power * a.front().row(k).transpose();

    Trajectory::Blocks partials(a.size(), Trajectory::PolynomialCoefficients::Zero());
    power = 1.;
    for (int k = 0; k < a.front().rows(); ++k, power *= 0.5)
        partials.front().row(k) = power * midpoint.transpose();

    Eigen::MatrixXd dq;
    Eigen::VectorXd dh;
    trajectory.backward(partials, Eigen::VectorXd::Ones(h.size()), dq, dh);
    std::cout << "Interior rows = " << trajectory.reducedRows()
              << "\ndJ/dQ =\n" << dq << "\ndJ/dh = " << dh.transpose() << '\n';
    return trajectory.reducedRows() == q.rows() && !trajectory.usesFallback() &&
                   dq.rows() == q.rows() && dh.size() == h.size() && dq.allFinite() && dh.allFinite()
               ? 0
               : 1;
}
