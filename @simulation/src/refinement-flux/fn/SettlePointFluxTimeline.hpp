#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/schema/PointFluxTimeline.hpp"
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<world::MaterialPointInput, std::string> settlePointFluxTimeline(
    const world::MaterialFields& fields, std::uint32_t point, const PointFluxTimeline& timeline);
} // namespace derivean::simulation::transfer::detail
