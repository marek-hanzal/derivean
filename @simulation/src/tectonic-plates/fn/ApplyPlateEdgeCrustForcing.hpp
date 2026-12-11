#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/PlateEdgeCrustForcing.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::tectonicPlates {

// Validate and apply per-edge crustal slab-pull torque (using exact midpoint normal) and collisional drag multiplier.
[[nodiscard]] inline double applyPlateEdgeCrustForcing(const sphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
                                                       std::uint32_t firstIdentifier, std::uint32_t secondIdentifier,
                                                       std::size_t firstSlot, std::size_t secondSlot,
                                                       const math::Vector3Double& edgePositionMeters,
                                                       std::span<const PlateEdgeCrustForcing> edgeCrustForcings,
                                                       std::vector<math::Vector3Double>& plateDrivingTorques) noexcept {
    if (edgeCrustForcings.empty()) {
        return 1.0;
    }
    const auto& forcing = edgeCrustForcings[edgeIndex];
    const bool platePairMatches =
        (forcing.expectedFirstPlateIdentifier == 0U && forcing.expectedSecondPlateIdentifier == 0U) ||
        (forcing.expectedFirstPlateIdentifier == firstIdentifier &&
         forcing.expectedSecondPlateIdentifier == secondIdentifier);
    if (!platePairMatches) {
        return 1.0;
    }
    if (forcing.subductingSide != 0 && std::isfinite(forcing.slabPullForcePerMeterNewtons) &&
        forcing.slabPullForcePerMeterNewtons > 0.0) {
        const auto& edge = grid.edges[edgeIndex];
        const std::size_t subductingSlot = forcing.subductingSide < 0 ? firstSlot : secondSlot;
        const auto chord =
            math::subtractVectors(grid.cellDirections[edge.secondCellIndex], grid.cellDirections[edge.firstCellIndex]);
        const auto midpointNormalFirstToSecond =
            math::normalizeVector(math::projectOntoTangentPlane(chord, edge.midpointDirection));
        const auto pullDirection = forcing.subductingSide < 0 ? midpointNormalFirstToSecond
                                                              : math::scaleVector(midpointNormalFirstToSecond, -1.0);
        const auto slabPullForce =
            math::scaleVector(pullDirection, forcing.slabPullForcePerMeterNewtons * edge.edgeLengthMeters);
        plateDrivingTorques[subductingSlot] = math::addVectors(
            plateDrivingTorques[subductingSlot], math::computeCrossProduct(edgePositionMeters, slabPullForce));
    }
    return (std::isfinite(forcing.marginResistanceMultiplier) && forcing.marginResistanceMultiplier > 1.0)
               ? forcing.marginResistanceMultiplier
               : 1.0;
}

} // namespace derivean::simulation::tectonicPlates
