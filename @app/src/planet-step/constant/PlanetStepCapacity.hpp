#pragma once

#include <cstddef>

namespace derivean::application {

// Each pending pulse owns an inventory and a map. At three frames per batch
// on a 60 Hz display, ceil(128 / 20) slots keep up without issuing early.
inline constexpr std::size_t maximumLivePulses = 7;

} // namespace derivean::application
