#include "column-tectonics/fn/ComputeSlabPullLoadInternal.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

CellSlabDrivingForces accumulateCellSlabDrivingForces(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::size_t cellIndex, double gravity, double effectiveSlabLength, std::span<const double> activeEdgeYieldFraction,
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
    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data() + cellIndex * 6U;
    const double loadSelf = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
    const double damageSelf = columns.brittleDamage[cellIndex];
    const double elevationSelf = columns.elevationMeters[cellIndex];
    const core::Vector3Double plateVelocitySelf = resolvePlateVelocity(cellIndex);
    bool hasMantleVelocitySelf = false;
    core::Vector3Double mantleVelocitySelf{};

    CellSlabDrivingForces drivingForces{};
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = incidentNeighbors[slot];
        const double loadNeighbor = columns.slabPullLoadKilogramsPerSquareMeter[neighborIndex];
        if (!(loadSelf > 1.0) && !(loadNeighbor > 1.0)) {
            continue;
        }
        const std::uint32_t edgeIndex = cellEdges[slot];
        const double yieldFraction =
            edgeIndex < activeEdgeYieldFraction.size() ? activeEdgeYieldFraction[edgeIndex] : 0.0;
        const double pairEdgeDamage =
            planetColumns::evaluatePairEdgeDamage(damageSelf, columns.brittleDamage[neighborIndex]);
        // Stern (2004, EPSL 226:275-292), Cloetingh, Wortel & Vlaar (1989), and Mueller & Phillips (1991):
        // intact passive continental margins resist spontaneous ring-subduction bootstrapping; full slab pull
        // transmits only across a localized through-going megathrust (or strongly yielding induced convergent fault).
        const double megathrustActivity =
            std::max(pairEdgeDamage, slabPullYieldInitiationCouplingWeight * yieldFraction);
        const double megathrustGate = math::evaluateSmoothStep(
            slabPullDamageInitiationThreshold, slabPullDamageFullLocalizationThreshold, megathrustActivity);
        if (!(megathrustGate > 0.0)) {
            continue;
        }
        const auto& edge = grid.edges[edgeIndex];
        const bool isFirst = (edge.firstCellIndex == cellIndex);
        const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
        const auto& neighborTangent = isFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;

        const core::Vector3Double plateVelocityNeighbor = resolvePlateVelocity(neighborIndex);
        const double plateConvergence = core::computeDotProduct(plateVelocitySelf, tangent) +
                                        core::computeDotProduct(plateVelocityNeighbor, neighborTangent);
        // Require actual non-divergent plate motion with a C^1 smoothstep across [-2e-12, 0] m/s so stationary
        // passive margins and broad mantle downwellings cannot self-bootstrap 360-degree ring subduction, while
        // marginal trench edges crossing zero convergence never trigger a discontinuous slab-pull step cliff.
        constexpr double nonDivergentPlateConvergenceStartMetersPerSecond = -2.0e-12;
        constexpr double nonDivergentPlateConvergenceFullMetersPerSecond = 0.0;
        const double nonDivergentPlateGate =
            math::evaluateSmoothStep(nonDivergentPlateConvergenceStartMetersPerSecond,
                                     nonDivergentPlateConvergenceFullMetersPerSecond, plateConvergence);
        if (!(nonDivergentPlateGate > 0.0)) {
            continue;
        }
        if (!hasMantleVelocitySelf) {
            mantleVelocitySelf =
                core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex],
                                                   columns.mantleVelocityEastMetersPerSecond[cellIndex]),
                                 core::scaleVector(grid.cellNorthTangents[cellIndex],
                                                   columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
            hasMantleVelocitySelf = true;
        }
        const core::Vector3Double mantleVelocityNeighbor =
            core::addVectors(core::scaleVector(grid.cellEastTangents[neighborIndex],
                                               columns.mantleVelocityEastMetersPerSecond[neighborIndex]),
                             core::scaleVector(grid.cellNorthTangents[neighborIndex],
                                               columns.mantleVelocityNorthMetersPerSecond[neighborIndex]));
        const double mantleConvergence = core::computeDotProduct(mantleVelocitySelf, tangent) +
                                         core::computeDotProduct(mantleVelocityNeighbor, neighborTangent);
        const double netConvergence = plateConvergence + (slabPullMantleConvergenceNucleationWeight * megathrustGate) *
                                                             std::max(0.0, mantleConvergence);
        if (!(netConvergence > 0.0)) {
            continue;
        }
        const double convergenceGate =
            nonDivergentPlateGate *
            (netConvergence / (netConvergence + slabPullConvergenceReferenceVelocityMetersPerSecond));
        const double elevationNeighbor = columns.elevationMeters[neighborIndex];

        const double canonicalPolarity =
            isFirst ? computeSignedFaceSubductionPolarity(loadSelf, loadNeighbor, elevationSelf, elevationNeighbor,
                                                          mantleVelocitySelf, mantleVelocityNeighbor, tangent,
                                                          neighborTangent)
                    : computeSignedFaceSubductionPolarity(loadNeighbor, loadSelf, elevationNeighbor, elevationSelf,
                                                          mantleVelocityNeighbor, mantleVelocitySelf, neighborTangent,
                                                          tangent);
        const double selfSubductionPolarity = isFirst ? canonicalPolarity : -canonicalPolarity;

        if (selfSubductionPolarity > 0.0 && loadSelf > 1.0) {
            const double weight = megathrustGate * convergenceGate * selfSubductionPolarity;
            if (weight > 0.0) {
                const double slabForceNewtons = slabPullTransmissionEfficiency * weight * loadSelf * gravity *
                                                effectiveSlabLength * edge.edgeLengthMeters;
                drivingForces.subductingPullForce =
                    core::addVectors(drivingForces.subductingPullForce, core::scaleVector(tangent, slabForceNewtons));
            }
        } else if (selfSubductionPolarity < 0.0 && slabSuctionToSlabPullRatio > 0.0 && loadNeighbor > 1.0) {
            // Conrad & Lithgow-Bertelloni (2004, JGR 109 B10407) trench-rollback mantle-wedge slab suction acts on
            // both continental margins and mature intra-oceanic overriding plates (H_f == 0, e.g. Mariana / Tonga /
            // Philippine Sea arcs) while vanishing smoothly on uncoupled thin (< 15 km) newly accreted ridges.
            const double selfFelsicRatio = columns.felsicThicknessMeters[cellIndex] / 18'000.0;
            const double felsicOverridingCoupling =
                (selfFelsicRatio * selfFelsicRatio) / (1.0 + selfFelsicRatio * selfFelsicRatio);
            const double lithosphericLidOverridingCoupling =
                overridingLidBaseSlabSuctionCouplingFraction *
                math::evaluateSmoothStep(minimumOverridingLidThicknessForSuctionMeters,
                                         matureOverridingLidThicknessForSuctionMeters,
                                         columns.lithosphereThicknessMeters[cellIndex]);
            const double overridingPlateCoupling =
                std::max(felsicOverridingCoupling, lithosphericLidOverridingCoupling);
            if (overridingPlateCoupling > 1.0e-3) {
                const double suctionWeight =
                    overridingPlateCoupling * megathrustGate * convergenceGate * (-selfSubductionPolarity);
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
