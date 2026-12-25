#include "column-tectonics/fn/ComputeSlabPullLoadInternal.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

CellSlabDrivingForces accumulateCellSlabDrivingForces(
    const planetColumns::PlanetColumns& columns, std::size_t cellIndex, double gravity, double effectiveSlabLength,
    std::span<const double> activeEdgeYieldFraction,
    std::span<const core::Vector3Double> overridePlateVelocityVectorsMetersPerSecond) noexcept {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const bool hasOverrideVelocity = overridePlateVelocityVectorsMetersPerSecond.size() == cellCount;
    const auto resolvePlateVelocity = [&](std::size_t index) noexcept -> core::Vector3Double {
        if (hasOverrideVelocity) {
            return overridePlateVelocityVectorsMetersPerSecond[index];
        }
        return core::addVectors(
            core::scaleVector(grid.cellEastTangents[index], columns.plateVelocityEastMetersPerSecond[index]),
            core::scaleVector(grid.cellNorthTangents[index], columns.plateVelocityNorthMetersPerSecond[index]));
    };

    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    const auto& cellEdges = grid.cellIncidentEdgeIndices[cellIndex];
    const double loadSelf = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
    const double elevationSelf = columns.elevationMeters[cellIndex];
    const core::Vector3Double mantleVelocitySelf = core::addVectors(
        core::scaleVector(grid.cellEastTangents[cellIndex], columns.mantleVelocityEastMetersPerSecond[cellIndex]),
        core::scaleVector(grid.cellNorthTangents[cellIndex], columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
    const core::Vector3Double plateVelocitySelf = resolvePlateVelocity(cellIndex);

    CellSlabDrivingForces drivingForces{};
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = cellEdges[slot];
        const auto& edge = grid.edges[edgeIndex];
        const double pairEdgeDamage = planetColumns::evaluatePairEdgeDamage(
            columns.brittleDamage[edge.firstCellIndex], columns.brittleDamage[edge.secondCellIndex]);
        const double yieldFraction =
            edgeIndex < activeEdgeYieldFraction.size() ? activeEdgeYieldFraction[edgeIndex] : 0.0;
        const double damage = std::max(pairEdgeDamage, yieldFraction);
        if (!(damage > 1.0e-3)) {
            continue;
        }
        const bool isFirst = (edge.firstCellIndex == cellIndex);
        const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
        const double loadNeighbor = columns.slabPullLoadKilogramsPerSquareMeter[neighborIndex];
        if (!(loadSelf > 1.0) && !(loadNeighbor > 1.0)) {
            continue;
        }
        const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
        const auto& neighborTangent = isFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;

        const core::Vector3Double plateVelocityNeighbor = resolvePlateVelocity(neighborIndex);
        const core::Vector3Double mantleVelocityNeighbor =
            core::addVectors(core::scaleVector(grid.cellEastTangents[neighborIndex],
                                               columns.mantleVelocityEastMetersPerSecond[neighborIndex]),
                             core::scaleVector(grid.cellNorthTangents[neighborIndex],
                                               columns.mantleVelocityNorthMetersPerSecond[neighborIndex]));
        const double plateConvergence = core::computeDotProduct(plateVelocitySelf, tangent) +
                                        core::computeDotProduct(plateVelocityNeighbor, neighborTangent);
        const double mantleConvergence = core::computeDotProduct(mantleVelocitySelf, tangent) +
                                         core::computeDotProduct(mantleVelocityNeighbor, neighborTangent);
        // Require actual non-divergent plate motion so stationary cells inside broad mantle downwellings
        // cannot stack parallel phantom slab pulls; gentle 0.15 * mantleConvergence seeds nascent trenches.
        if (plateConvergence < -1.0e-12) {
            continue;
        }
        const double netConvergence = plateConvergence + 0.15 * std::max(0.0, mantleConvergence);
        if (!(netConvergence > 0.0)) {
            continue;
        }
        const double convergenceGate =
            netConvergence / (netConvergence + slabPullConvergenceReferenceVelocityMetersPerSecond);
        const double elevationNeighbor = columns.elevationMeters[neighborIndex];

        // Resolve one canonical signed polarity per edge in (firstCellIndex, secondCellIndex) order so
        // opposing sides of the same face can never both subduct simultaneously.
        const double canonicalPolarity =
            isFirst ? computeSignedFaceSubductionPolarity(loadSelf, loadNeighbor, elevationSelf, elevationNeighbor,
                                                          mantleVelocitySelf, mantleVelocityNeighbor, tangent,
                                                          neighborTangent)
                    : computeSignedFaceSubductionPolarity(loadNeighbor, loadSelf, elevationNeighbor, elevationSelf,
                                                          mantleVelocityNeighbor, mantleVelocitySelf, neighborTangent,
                                                          tangent);
        const double selfSubductionPolarity = isFirst ? canonicalPolarity : -canonicalPolarity;

        // Case A: self is the unique winning dense subducting oceanic plate pulled trenchward (+tangent).
        if (selfSubductionPolarity > 0.0 && loadSelf > 1.0) {
            const double weight = (damage * damage) * convergenceGate * selfSubductionPolarity;
            if (weight > 0.0) {
                const double slabForceNewtons = slabPullTransmissionEfficiency * weight * loadSelf * gravity *
                                                effectiveSlabLength * edge.edgeLengthMeters;
                drivingForces.subductingPullForce =
                    core::addVectors(drivingForces.subductingPullForce, core::scaleVector(tangent, slabForceNewtons));
            }
        } else if (selfSubductionPolarity < 0.0 && slabSuctionToSlabPullRatio > 0.0 && loadNeighbor > 1.0 &&
                   loadNeighbor > loadSelf) {
            // Case B: neighbor is the unique winning subducting slab pulling mature overriding continental
            // plate self trenchward (+tangent = self -> neighbor; Conrad & Lithgow-Bertelloni 2004).
            // Smoothly gated to mature buoyant continental lithosphere (H_f scale 18 km) so deep cratonic
            // roots couple to wedge suction during supercontinent breakup without stretching nascent arcs.
            const double selfFelsicRatio = columns.felsicThicknessMeters[cellIndex] / 18'000.0;
            const double overridingPlateCoupling =
                (selfFelsicRatio * selfFelsicRatio) / (1.0 + selfFelsicRatio * selfFelsicRatio);
            if (overridingPlateCoupling > 1.0e-3) {
                const double suctionWeight =
                    overridingPlateCoupling * (damage * damage) * convergenceGate * (-selfSubductionPolarity);
                if (suctionWeight > 0.0) {
                    const double suctionForceNewtons = slabSuctionToSlabPullRatio * slabPullTransmissionEfficiency *
                                                       suctionWeight * loadNeighbor * gravity * effectiveSlabLength *
                                                       edge.edgeLengthMeters;
                    drivingForces.overridingSuctionForce = core::addVectors(
                        drivingForces.overridingSuctionForce, core::scaleVector(tangent, suctionForceNewtons));
                    drivingForces.maximumAdjacentSlabLoad =
                        std::max(drivingForces.maximumAdjacentSlabLoad, loadNeighbor);
                }
            }
        }
    }
    return drivingForces;
}

} // namespace derivean::simulation::columnTectonics::detail
