#pragma once

#include "column-hydrosphere/schema/DepressionMergeTree.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

// Module-shared thread_local routing workspace reused across evolveColumnHydrosphere and
// relevelHydrostaticSurfaceBasins to avoid duplicate ~5 MB DepressionMergeTree and routing-vector residency.
struct HydrosphereRoutingWorkspace {
    std::vector<double> unloadedBedrockElevations;
    std::vector<double> routedColumnWaterMass;
    std::vector<std::uint8_t> subBoilingMask;
    DepressionMergeTree mergeTree{};
};

[[nodiscard]] HydrosphereRoutingWorkspace& acquireThreadLocalHydrosphereRoutingWorkspace() noexcept;

} // namespace derivean::simulation::columnHydrosphere::detail
