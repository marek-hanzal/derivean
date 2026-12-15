#pragma once
#include <cstddef>

namespace derivean::render {
inline constexpr std::size_t flightBudgetBytes = 256 * 1024 * 1024;
inline constexpr std::size_t maximumFlightBuffers = 16384;
} // namespace derivean::render
