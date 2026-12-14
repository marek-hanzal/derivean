#pragma once
#include <cstddef>

namespace derivean::simulation::initialEquilibrium {
// Cover the 64-shell radial study and every desktop mesh. Three dense matrices then fit in 122 MiB.
inline constexpr std::size_t maximumTangentNodeCount = 1 + 64 * 12;
} // namespace derivean::simulation::initialEquilibrium
