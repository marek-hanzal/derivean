#pragma once

#include "column-mantle/schema/MantleAdvectionContext.hpp"
#include "column-mantle/schema/MantleTransportWorkspace.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnMantle::detail {

[[nodiscard]] inline double gatherAntisymmetricCellEnergyDelta(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                               std::span<const double> edgeEnergyFluxJoules,
                                                               std::size_t cellIndex) noexcept {
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    double energyDelta = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
        energyDelta -= sign * edgeEnergyFluxJoules[edgeIndex];
    }
    return energyDelta;
}

[[nodiscard]] inline double gatherAntisymmetricActiveCellEnergyDelta(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> edgeEnergyFluxJoules,
    const std::uint8_t* activeEdgeFlagsPointer, std::size_t cellIndex) noexcept {
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    double energyDelta = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        if (activeEdgeFlagsPointer[edgeIndex] == 0U) {
            continue;
        }
        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
        energyDelta -= sign * edgeEnergyFluxJoules[edgeIndex];
    }
    return energyDelta;
}

void computeMantleAdvectionAndOverturningMassFluxes(const planetColumns::PlanetColumns& columns,
                                                    std::span<const core::Vector3Double> mantleVelocityVectors,
                                                    double durationSeconds, MantleAdvectionContext& context,
                                                    MantleTransportWorkspace& workspace, core::WorkQueue* workQueue);

void commitPositivityLimitedAntisymmetricEdgeEnergyFluxes(planetColumns::PlanetColumns& columns,
                                                          const MantleAdvectionContext& context,
                                                          MantleTransportWorkspace& workspace,
                                                          core::WorkQueue* workQueue, bool activeSubsetOnly = false);

void applyMantleAdvectionAndOverturningSubstep(planetColumns::PlanetColumns& columns,
                                               const MantleAdvectionContext& context,
                                               MantleTransportWorkspace& workspace, core::WorkQueue* workQueue,
                                               bool activeSubsetOnly = false);

[[nodiscard]] bool applyLocalBoundaryLayerConservativeExchange(planetColumns::PlanetColumns& columns,
                                                               const MantleAdvectionContext& context,
                                                               double convectionDepthMeters, double durationSeconds,
                                                               MantleTransportWorkspace& workspace,
                                                               core::WorkQueue* workQueue);

[[nodiscard]] bool applyMantleConservativeLateralDiffusion(planetColumns::PlanetColumns& columns,
                                                           const MantleAdvectionContext& context,
                                                           double durationSeconds, MantleTransportWorkspace& workspace,
                                                           core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnMantle::detail
