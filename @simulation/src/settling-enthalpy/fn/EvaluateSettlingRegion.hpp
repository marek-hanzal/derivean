#pragma once

#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-enthalpy/schema/SettlingRegion.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::simulation::settlingEnthalpy {

// The shells beneath firstActiveShell remain at their initial homogeneous density.
[[nodiscard]] std::optional<SettlingRegion> evaluateSettlingRegion(
    const CoupledSettlingConfiguration& configuration, double elapsedSeconds, std::size_t firstActiveShell,
    std::optional<std::uint64_t> seed = std::nullopt
);

} // namespace derivean::simulation::settlingEnthalpy
