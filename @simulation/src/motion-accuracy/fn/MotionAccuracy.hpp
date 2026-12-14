#pragma once
#include "refinement-graph/schema/RefinementInputs.hpp"
#include <cstddef>
#include <stop_token>

namespace derivean::simulation::motion {
// Reevaluate the current private view at each S03 interval start, including retries.
[[nodiscard]] refinement::RefinementRequestLaw motionAccuracy(std::size_t maximumResultPoints,
                                                               std::stop_token cancellation);
} // namespace derivean::simulation::motion
