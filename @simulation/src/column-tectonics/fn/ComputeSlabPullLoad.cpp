#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoadInternal.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics {
namespace detail {

double recomputeColumnSlabPullBuoyancyLoads(planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t slabChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, slabChunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumLoadBuffer(chunkCount, 0.0);
    double* chunkMaximumLoad = chunkMaximumLoadBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, slabChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumLoad = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double load = computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, columnIndex);
                columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] = load;
                localMaximumLoad = std::max(localMaximumLoad, load);
            }
            chunkMaximumLoad[chunkIndex] = localMaximumLoad;
        });
    double maximumSlabPullLoad = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        maximumSlabPullLoad = std::max(maximumSlabPullLoad, chunkMaximumLoad[chunkIndex]);
    }
    return maximumSlabPullLoad;
}

void evaluateSlabPullForces(const planetColumns::PlanetColumns& columns,
                            std::vector<core::Vector3Double>& slabPullForcesNewtonsOutput,
                            double& maximumSlabPullLoadOutput, core::WorkQueue* workQueue,
                            std::span<const double> activeEdgeYieldFraction,
                            std::vector<double>* slabDragStiffnessNewtonsSecondsPerMeterOutput,
                            bool recomputeBuoyancyLoad,
                            std::span<const core::Vector3Double> overridePlateVelocityVectorsMetersPerSecond,
                            planetColumns::PlanetColumns* diagnosticsColumnsOutput, bool writeTrenchForceDiagnostics) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    slabPullForcesNewtonsOutput.assign(cellCount, core::Vector3Double{});
    if (slabDragStiffnessNewtonsSecondsPerMeterOutput != nullptr) {
        slabDragStiffnessNewtonsSecondsPerMeterOutput->assign(cellCount, 0.0);
    }

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double mantleDepth = std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double effectiveSlabLength = std::min(referenceSubductedSlabLengthMeters, 0.20 * mantleDepth);
    const std::size_t slabChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);

    if (recomputeBuoyancyLoad && diagnosticsColumnsOutput != nullptr) {
        maximumSlabPullLoadOutput = recomputeColumnSlabPullBuoyancyLoads(*diagnosticsColumnsOutput, workQueue);
    }

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const std::uint32_t* incidentNeighborsPointer = compactGeometry->cellIncidentNeighbors.data();
    const double* slabLoadPointer = columns.slabPullLoadKilogramsPerSquareMeter.data();
    const double* brittleDamagePointer = columns.brittleDamage.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, slabChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double loadSelf = slabLoadPointer[cellIndex];
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = cellIndex * 6U;
                const auto& cellEdges = grid.cellIncidentEdgeIndices[cellIndex];
                bool hasAnyActiveSlabEdge = false;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = incidentNeighborsPointer[baseSlot + slot];
                    if (!(loadSelf > 1.0) && !(slabLoadPointer[neighborIndex] > 1.0)) {
                        continue;
                    }
                    const std::uint32_t edgeIndex = cellEdges[slot];
                    const double yieldFraction =
                        edgeIndex < activeEdgeYieldFraction.size() ? activeEdgeYieldFraction[edgeIndex] : 0.0;
                    if (yieldFraction > 1.0e-3 ||
                        planetColumns::evaluatePairEdgeDamage(brittleDamagePointer[cellIndex],
                                                              brittleDamagePointer[neighborIndex]) > 1.0e-3) {
                        hasAnyActiveSlabEdge = true;
                        break;
                    }
                }
                if (!hasAnyActiveSlabEdge) {
                    if (diagnosticsColumnsOutput != nullptr && writeTrenchForceDiagnostics) {
                        diagnosticsColumnsOutput->slabPullForceNewtonsPerMeter[cellIndex] = 0.0;
                        diagnosticsColumnsOutput->slabPullDirectionEast[cellIndex] = 0.0;
                        diagnosticsColumnsOutput->slabPullDirectionNorth[cellIndex] = 0.0;
                    }
                    continue;
                }

                CellSlabDrivingForces drivingForces = accumulateCellSlabDrivingForces(
                    columns, *compactGeometry, cellIndex, gravity, effectiveSlabLength, activeEdgeYieldFraction,
                    overridePlateVelocityVectorsMetersPerSecond);

                const auto& normal = grid.cellDirections[cellIndex];
                const double cellWidthMeters = std::sqrt(std::max(grid.cellAreasSquareMeters[cellIndex], 1.0));
                const double maximumSingleSlabForceNewtons =
                    slabPullTransmissionEfficiency * loadSelf * gravity * effectiveSlabLength * cellWidthMeters;
                const double subductingPullMagnitude = projectAndClampTangentForce(
                    drivingForces.subductingPullForce, normal, maximumSingleSlabForceNewtons);

                const double maximumSingleSuctionForceNewtons =
                    slabSuctionToSlabPullRatio * slabPullTransmissionEfficiency *
                    drivingForces.maximumAdjacentSlabLoad * gravity * effectiveSlabLength * cellWidthMeters;
                const double overridingSuctionMagnitude = projectAndClampTangentForce(
                    drivingForces.overridingSuctionForce, normal, maximumSingleSuctionForceNewtons);

                if (slabDragStiffnessNewtonsSecondsPerMeterOutput != nullptr) {
                    // Upper-mantle channel Stokes hinge drag plus Conrad & Hager (1999) / Buffett (2006) viscous
                    // slab-hinge bending dissipation C_bend = (2/3) * eta_bend * (H_L / R_bend)^3 * W_trench on the
                    // subducting plate: scales identically with active trench width W_trench (mesh-independent across
                    // L4..L7) and regulates Archean/Proterozoic and old-slab trench speeds to Earth-like ~4-12 cm/yr
                    // without suppressing subduction nucleation or continental arc growth.
                    const double subductingSlabAreaMetersSquared =
                        (loadSelf > 1.0 && subductingPullMagnitude > 0.0)
                            ? (subductingPullMagnitude / (slabPullTransmissionEfficiency * loadSelf * gravity))
                            : 0.0;
                    const double overridingWedgeAreaMetersSquared =
                        (drivingForces.maximumAdjacentSlabLoad > 1.0 && overridingSuctionMagnitude > 0.0)
                            ? (overridingSuctionMagnitude /
                               (slabPullTransmissionEfficiency * drivingForces.maximumAdjacentSlabLoad * gravity))
                            : 0.0;
                    const double totalSlabAreaMetersSquared =
                        subductingSlabAreaMetersSquared + overridingWedgeAreaMetersSquared;
                    double totalHingeDragStiffness = 0.0;
                    if (totalSlabAreaMetersSquared > 0.0) {
                        const double mantleViscosity = columnMantle::computeEffectiveChannelViscosityPascalSeconds(
                            columns.mantleTemperatureKelvin[cellIndex]);
                        totalHingeDragStiffness +=
                            residualSlabHingeStabilityDragFactor *
                            (mantleViscosity / columnMantle::asthenosphereChannelThicknessMeters) *
                            totalSlabAreaMetersSquared;
                    }
                    if (subductingSlabAreaMetersSquared > 0.0 && effectiveSlabLength > 0.0) {
                        const double subductingTrenchWidthMeters =
                            subductingSlabAreaMetersSquared / effectiveSlabLength;
                        const double clampedLithosphereMeters =
                            std::clamp(columns.lithosphereThicknessMeters[cellIndex], 0.0,
                                       planetColumns::maximumLithosphereThicknessMeters);
                        const double thicknessToRadiusRatio =
                            clampedLithosphereMeters / slabBendingRadiusOfCurvatureMeters;
                        const double cubedRatio =
                            thicknessToRadiusRatio * thicknessToRadiusRatio * thicknessToRadiusRatio;
                        totalHingeDragStiffness += (2.0 / 3.0) * slabBendingEffectiveViscosityPascalSeconds *
                                                   cubedRatio * subductingTrenchWidthMeters;
                    }
                    (*slabDragStiffnessNewtonsSecondsPerMeterOutput)[cellIndex] = totalHingeDragStiffness;
                }

                const core::Vector3Double totalDrivingForce =
                    core::addVectors(drivingForces.subductingPullForce, drivingForces.overridingSuctionForce);
                slabPullForcesNewtonsOutput[cellIndex] = totalDrivingForce;

                // Record strictly the subducting oceanic slab-pull force for trench flexural bending & diagnostics.
                if (diagnosticsColumnsOutput != nullptr && writeTrenchForceDiagnostics) {
                    diagnosticsColumnsOutput->slabPullForceNewtonsPerMeter[cellIndex] =
                        cellWidthMeters > 0.0 ? (subductingPullMagnitude / cellWidthMeters) : 0.0;
                    if (subductingPullMagnitude > 1.0e-6) {
                        const core::Vector3Double unitPull =
                            core::scaleVector(drivingForces.subductingPullForce, 1.0 / subductingPullMagnitude);
                        diagnosticsColumnsOutput->slabPullDirectionEast[cellIndex] =
                            core::computeDotProduct(unitPull, grid.cellEastTangents[cellIndex]);
                        diagnosticsColumnsOutput->slabPullDirectionNorth[cellIndex] =
                            core::computeDotProduct(unitPull, grid.cellNorthTangents[cellIndex]);
                    } else {
                        diagnosticsColumnsOutput->slabPullDirectionEast[cellIndex] = 0.0;
                        diagnosticsColumnsOutput->slabPullDirectionNorth[cellIndex] = 0.0;
                    }
                }
            }
        });
}

} // namespace detail

void computeSlabPullForces(planetColumns::PlanetColumns& columns,
                           std::vector<core::Vector3Double>& slabPullForcesNewtonsOutput,
                           double& maximumSlabPullLoadOutput, core::WorkQueue* workQueue,
                           std::span<const double> activeEdgeYieldFraction,
                           std::vector<double>* slabDragStiffnessNewtonsSecondsPerMeterOutput,
                           bool recomputeBuoyancyLoad) {
    detail::evaluateSlabPullForces(columns, slabPullForcesNewtonsOutput, maximumSlabPullLoadOutput, workQueue,
                                   activeEdgeYieldFraction, slabDragStiffnessNewtonsSecondsPerMeterOutput,
                                   recomputeBuoyancyLoad, {}, &columns);
}

} // namespace derivean::simulation::columnTectonics
