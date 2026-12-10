#include "tectonic-plates/fn/ClassifyPlateBoundaries.hpp"

#include <cstddef>

namespace derivean::simulation::tectonicPlates {

void classifyTectonicPlateBoundaries(const sphere::VoronoiSphereGrid& grid,
                                     const std::unordered_map<std::uint32_t, std::size_t>& plateSlotByIdentifier,
                                     TectonicPlatePlanetState& plateState) {
    plateState.divergentBoundaryLengthMeters = 0.0;
    plateState.convergentBoundaryLengthMeters = 0.0;
    plateState.transformBoundaryLengthMeters = 0.0;

    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        auto& edgeState = plateState.edges[edgeIndex];
        const std::uint32_t firstIdentifier = plateState.cells[edge.firstCellIndex].plateIdentifier;
        const std::uint32_t secondIdentifier = plateState.cells[edge.secondCellIndex].plateIdentifier;
        const auto firstSlot = plateSlotByIdentifier.find(firstIdentifier);
        const auto secondSlot = plateSlotByIdentifier.find(secondIdentifier);
        if (firstIdentifier == 0U || secondIdentifier == 0U || firstIdentifier == secondIdentifier ||
            firstSlot == plateSlotByIdentifier.end() || secondSlot == plateSlotByIdentifier.end()) {
            edgeState.boundaryKind = PlateBoundaryKind::Interior;
            edgeState.normalConvergenceMetersPerSecond = 0.0;
            edgeState.tangentialSlipMetersPerSecond = 0.0;
            continue;
        }

        const auto kinematics = evaluatePlateBoundaryEdgeKinematics(
            grid, edgeIndex, plateState.plates[firstSlot->second].eulerPoleAngularVelocityRadiansPerSecond,
            plateState.plates[secondSlot->second].eulerPoleAngularVelocityRadiansPerSecond);
        edgeState.boundaryKind = kinematics.boundaryKind;
        edgeState.normalConvergenceMetersPerSecond = kinematics.normalConvergenceMetersPerSecond;
        edgeState.tangentialSlipMetersPerSecond = kinematics.tangentialSlipMetersPerSecond;

        if (kinematics.boundaryKind == PlateBoundaryKind::Divergent) {
            plateState.divergentBoundaryLengthMeters += edge.edgeLengthMeters;
        } else if (kinematics.boundaryKind == PlateBoundaryKind::Convergent) {
            plateState.convergentBoundaryLengthMeters += edge.edgeLengthMeters;
        } else if (kinematics.boundaryKind == PlateBoundaryKind::Transform) {
            plateState.transformBoundaryLengthMeters += edge.edgeLengthMeters;
        }
    }
}

} // namespace derivean::simulation::tectonicPlates
