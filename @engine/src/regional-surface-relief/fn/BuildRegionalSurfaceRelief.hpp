#pragma once

#include "lid-voxel-column/fn/MakeLidVoxelColumn.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/fn/BuildRegionalLidDeformation.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline RegionalSurfaceRelief buildRegionalSurfaceRelief(
    const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling, double radiusMeters) {
    RegionalSurfaceRelief result{};
    for (std::size_t region = 0; region < result.columns.size(); ++region) {
        const auto& contraction = cooling.surfaceContraction[region];
        double substrate =
            cooling.lidTransport ? cooling.lidTransport->substrateVolumeChangeCubicMetersPerSquareMeter[region] : 0.0;
        if (const auto& melt = cooling.meltCooling) {
            for (std::size_t side = 0; side < melt->regions.size(); ++side) {
                if (region == melt->regions[side]) {
                    substrate += melt->coverDisplacementsMeters[side];
                }
            }
        }
        result.columns[region] = makeLidVoxelColumn(contraction.volumeChangeCubicMetersPerSquareMeter,
                                                    contraction.solidDepthMeters, substrate, radiusMeters);
    }
    if (cooling.lidDeformation) {
        const auto& lid = *cooling.lidDeformation;
        result.lidDeformations.reserve(lid.contactCount);
        for (std::size_t index = 0; index < lid.contactCount; ++index) {
            result.lidDeformations.push_back(buildRegionalLidDeformation(lid, index, cooling.lidTransport.has_value()));
        }
    }
    return result;
}

} // namespace derivean::engine::surfaceExplorer
