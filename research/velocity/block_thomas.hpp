#pragma once

// Compatibility only for existing research clients. New code uses nubs::BlockTrajectory.
#include <nubs/compact.hpp>

namespace experiment
{
template <int B> using BlockThomas = nubs::solver::BlockThomas<B>;
template <int S> using BlockTrajectory = nubs::BlockTrajectory<S>;
} // namespace experiment
