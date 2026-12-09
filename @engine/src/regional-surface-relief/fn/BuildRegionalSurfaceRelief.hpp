#pragma once

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/fn/BuildRegionalLidDeformation.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline RegionalSurfaceRelief buildRegionalSurfaceRelief(
    const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling, double radiusMeters) noexcept {
    RegionalSurfaceRelief result{};
    for (std::size_t region = 0; region < result.columns.size(); ++region) {
        result.columns[region] = makeSurfaceVoxelColumn(
            cooling.surfaceContraction[region].volumeChangeCubicMetersPerSquareMeter, radiusMeters);
    }
    if (cooling.lidDeformation) {
        result.lidDeformations = std::array{buildRegionalLidDeformation(*cooling.lidDeformation, 0),
            buildRegionalLidDeformation(*cooling.lidDeformation, 1)};
    }
    return result;
}

} // namespace derivean::engine::surfaceExplorer
