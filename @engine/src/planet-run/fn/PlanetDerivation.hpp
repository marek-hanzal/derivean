#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include <stop_token>

namespace derivean::engine::planetRun {
// The returned laws borrow base. Keep it alive until synchronous sample execution returns.
[[nodiscard]] simulation::refinement::RefinementInputs planetDerivation(const Snapshot& base, std::size_t pointLimit,
                                                                        std::stop_token cancellation);
simulation::refinement::RefinementInputs planetDerivation(const Snapshot&&, std::size_t, std::stop_token) = delete;
} // namespace derivean::engine::planetRun
