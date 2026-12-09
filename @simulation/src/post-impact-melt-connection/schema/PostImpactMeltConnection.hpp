#pragma once

#include "post-impact-melt-connection/schema/PostImpactMeltPassage.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::simulation::postImpact {

struct PostImpactMeltConnection {
    std::size_t edgeIndex;
    std::array<std::uint32_t, 2> regions;
    std::array<double, 2> solidSurfaceDepthsMeters;
    std::array<std::optional<double>, 2> firstFullyLiquidDepthsMeters{};
    std::optional<PostImpactMeltPassage> passage{};
    // Same stored enthalpy reclassified with a high-pressure liquidus. The thermal history remains the reference history.
    bool pressureComparisonAvailable = false;
    std::optional<PostImpactMeltPassage> pressureComparisonPassage{};
};

} // namespace derivean::simulation::postImpact
