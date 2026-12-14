#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include <stop_token>

namespace derivean::engine::planetRun {
[[nodiscard]] simulation::refinement::RefinementInputs planetDerivation(const Snapshot& base, std::size_t pointLimit,
                                                                        std::stop_token cancellation);
} // namespace derivean::engine::planetRun
