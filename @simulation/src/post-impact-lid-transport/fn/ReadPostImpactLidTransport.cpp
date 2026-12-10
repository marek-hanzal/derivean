#include "post-impact-lid-transport/fn/ReadPostImpactLidTransport.hpp"

#include "post-impact-lid-transport/fn/ComputeLidSubstrateExchange.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "shear-rim/fn/ReadShearRim.hpp"

namespace derivean::simulation::postImpact {

std::optional<PostImpactLidTransport> readPostImpactLidTransport(const PostImpactLidDeformation& lid) {
    if (!shearFracture::readShearRim(lid.shear).throughCutAgeSeconds) {
        return std::nullopt;
    }
    const auto& grid = postImpactPlanetGrid();
    const auto exchange = computeLidSubstrateExchange(grid.cellAreasSquareMeters[lid.sharedRegionIndex],
                                                      lid.surroundingAreaSquareMeters, lid.shear.supportOffsetMeters);
    PostImpactLidTransport result{};
    result.substrateVolumeChangeCubicMetersPerSquareMeter[lid.sharedRegionIndex] =
        exchange.centralVolumeChangeCubicMetersPerSquareMeter;
    for (std::size_t contact = 0; contact < lid.contactCount; ++contact) {
        const auto& edge = grid.edges[lid.edgeIndices[contact]];
        const auto surroundingRegion =
            edge.firstCellIndex == lid.sharedRegionIndex ? edge.secondCellIndex : edge.firstCellIndex;
        result.substrateVolumeChangeCubicMetersPerSquareMeter[surroundingRegion] =
            exchange.surroundingVolumeChangeCubicMetersPerSquareMeter;
    }
    return result;
}

} // namespace derivean::simulation::postImpact
