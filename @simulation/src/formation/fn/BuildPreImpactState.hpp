#pragma once

#include "formation/schema/PreImpactState.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::formation {

// Step minus one. Only impactor share and incidence depend on the collision candidate.
[[nodiscard]] std::optional<PreImpactState> buildPreImpactState(std::uint64_t seed, double planetMassKilograms,
                                                                std::uint32_t collisionCandidate = 0) noexcept;

} // namespace derivean::simulation::formation
