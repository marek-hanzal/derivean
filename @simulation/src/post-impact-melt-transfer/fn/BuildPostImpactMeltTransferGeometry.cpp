#include "post-impact-melt-transfer/fn/BuildPostImpactMeltTransferGeometry.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
#include "post-impact-melt-connection/fn/PostImpactMeltEdgeIndex.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"

#include <algorithm>

namespace derivean::simulation::postImpact {

std::optional<PostImpactMeltTransferGeometry> buildPostImpactMeltTransferGeometry() {
    const auto& grid = postImpactPlanetGrid();
    const auto edgeIndex = postImpactMeltEdgeIndex(grid);
    const auto mantle = samplePostImpactState(0.0);
    if (edgeIndex == grid.edges.size() || !mantle || mantle->liquidVolumeFraction != 1.0 ||
        mantle->metallicIronMassFraction != 0.0) return std::nullopt;
    const auto* edge = &grid.edges[edgeIndex];

    // The isolated shallow layer has a fixed impermeable bottom. Bound depth relative to both spacing and radius.
    constexpr double shallowDepthRatio = 0.01;
    const double depth = shallowDepthRatio * std::min(grid.planetRadiusMeters, edge->centerDistanceMeters);
    const double specificEnthalpy = mixtureCooling::computeConstituentSpecificEnthalpyJoulesPerKilogram(coolingMaterials.front(),
        {mantle->temperatureKelvin, mantle->liquidVolumeFraction}, enthalpyReferenceTemperatureKelvin);
    return PostImpactMeltTransferGeometry{
        edgeIndex,
        {edge->firstCellIndex, edge->secondCellIndex},
        {grid.cellAreasSquareMeters[edge->firstCellIndex], grid.cellAreasSquareMeters[edge->secondCellIndex]},
        edge->edgeLengthMeters, edge->centerDistanceMeters, depth,
        mantle->densityKilogramsPerCubicMeter, surfaceGravityMetersPerSecondSquared,
        mantle->temperatureKelvin, specificEnthalpy,
    };
}

} // namespace derivean::simulation::postImpact
