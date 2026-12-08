#pragma once

#include "radial-segregation/schema/RadialSegregationConfiguration.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::simulation::radialSegregation {

[[nodiscard]] std::vector<double> buildInitialComposition(
    const RadialSegregationConfiguration& configuration, std::optional<std::uint64_t> seed
);

} // namespace derivean::simulation::radialSegregation
