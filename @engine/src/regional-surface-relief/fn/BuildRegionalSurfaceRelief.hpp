#pragma once

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/fn/BuildRegionalLidDeformation.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline RegionalSurfaceRelief buildRegionalSurfaceRelief(
    const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling, double radiusMeters) {
    RegionalSurfaceRelief result{};
    for (std::size_t region = 0; region < result.columns.size(); ++region) {
        result.columns[region] = makeSurfaceVoxelColumn(
            cooling.surfaceContraction[region].volumeChangeCubicMetersPerSquareMeter, radiusMeters);
    }
    if (cooling.lidDeformation) {
        const auto& lid = *cooling.lidDeformation;
        result.lidDeformations.reserve(lid.contactCount);
        for (std::size_t index = 0; index < lid.contactCount; ++index) {
            result.lidDeformations.push_back(buildRegionalLidDeformation(lid, index));
        }
    }
    return result;
}

} // namespace derivean::engine::surfaceExplorer
