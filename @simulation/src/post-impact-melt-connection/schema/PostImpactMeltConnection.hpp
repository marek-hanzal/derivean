#pragma once

#include "post-impact-melt-connection/schema/PostImpactMeltPassage.hpp"
#include "post-impact-melt-pressure/schema/PostImpactMeltPressure.hpp"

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
    std::optional<PostImpactMeltPressure> pressure{};
    bool pressureDependentPhaseLaw = false;
    // Same stored enthalpy reclassified with the other phase law, without rerunning the cooling history.
    bool comparisonAvailable = false;
    std::optional<PostImpactMeltPassage> comparisonPassage{};
};

} // namespace derivean::simulation::postImpact
