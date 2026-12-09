#pragma once

#include "radial-segregation/schema/RadialSegregationConfiguration.hpp"
#include "radial-segregation/schema/RadialSegregationState.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::radialSegregation {

[[nodiscard]] std::optional<RadialSegregationState> evaluateRadialSegregation(
    const RadialSegregationConfiguration& configuration,
    double elapsedSeconds,
    std::optional<std::uint64_t> seed = std::nullopt
);

} // namespace derivean::simulation::radialSegregation
