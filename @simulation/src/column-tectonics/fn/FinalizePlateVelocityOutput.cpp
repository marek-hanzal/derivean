#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/NoNetRotationProjection.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

double clampProjectAndMeasurePicardVelocityChange(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                  std::size_t adaptiveCellChunkSize, std::size_t cellChunkCount,
                                                  bool measureRelativeVelocityChange, PlateVelocityWorkspace& workspace,
                                                  core::WorkQueue* workQueue) {
    // Consistent drag-weighted zero-net-torque NNR projection (matching AssemblePlateRightHandSide.cpp's pre-solve
    // torque projection with cellTotalDragStiffness so committed velocities satisfy (K + C) v = f' with zero frame
    // fight across Picard warm starts), followed by uniform emergency CFL speed scaling if needed (preserving exact
    // zero net angular momentum, exact speed bound, and exact Killing invariance of rigid plate interiors).
    const std::uint32_t cellCount = grid.totalCellCount;
    const double* dragWeights = workspace.cellTotalDragStiffness.data();
    const auto* cellDirections = grid.cellDirections.data();
    auto* velocities = workspace.membraneWorkspace.displacementMeters.data();

    planetColumns::DeterministicChunkBuffer<std::array<double, 9U>> chunkIntegralsBuffer(cellChunkCount,
                                                                                         std::array<double, 9U>{});
    auto* chunkIntegrals = chunkIntegralsBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::array<world::CompensatedSum, 9U> localSums{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double weight = dragWeights[cellIndex];
                if (!(weight > 0.0)) {
                    continue;
                }
                const auto& normal = cellDirections[cellIndex];
                world::accumulate(localSums[0U], weight * (1.0 - normal.coordinateX * normal.coordinateX));
                world::accumulate(localSums[1U], -weight * normal.coordinateX * normal.coordinateY);
                world::accumulate(localSums[2U], -weight * normal.coordinateX * normal.coordinateZ);
                world::accumulate(localSums[3U], weight * (1.0 - normal.coordinateY * normal.coordinateY));
                world::accumulate(localSums[4U], -weight * normal.coordinateY * normal.coordinateZ);
                world::accumulate(localSums[5U], weight * (1.0 - normal.coordinateZ * normal.coordinateZ));

                const core::Vector3Double cross = core::computeCrossProduct(normal, velocities[cellIndex]);
                world::accumulate(localSums[6U], weight * cross.coordinateX);
                world::accumulate(localSums[7U], weight * cross.coordinateY);
                world::accumulate(localSums[8U], weight * cross.coordinateZ);
            }
            for (std::size_t component = 0U; component < 9U; ++component) {
                chunkIntegrals[chunkIndex][component] = world::combined(localSums[component]);
            }
        });

    std::array<world::CompensatedSum, 9U> totalSums{};
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        for (std::size_t component = 0U; component < 9U; ++component) {
            world::accumulate(totalSums[component], chunkIntegrals[chunkIndex][component]);
        }
    }
    const std::array<double, 6U> inertiaUpperTriangle{
        world::combined(totalSums[0U]), world::combined(totalSums[1U]), world::combined(totalSums[2U]),
        world::combined(totalSums[3U]), world::combined(totalSums[4U]), world::combined(totalSums[5U]),
    };
    const core::Vector3Double netAngularMomentum{
        world::combined(totalSums[6U]),
        world::combined(totalSums[7U]),
        world::combined(totalSums[8U]),
    };
    const core::Vector3Double angularVelocity =
        solveSymmetricRigidInertiaSystem(inertiaUpperTriangle, netAngularMomentum);

    planetColumns::DeterministicChunkBuffer<double> chunkMaximumSpeedSquaredBuffer(cellChunkCount, 0.0);
    double* chunkMaximumSpeedSquared = chunkMaximumSpeedSquaredBuffer.data();
    auto* previousVelocities = workspace.previousPicardVelocity.data();
    double* chunkDifferenceSquared = workspace.chunkVelocityDifferenceSquared.data();
    double* chunkNormSquared = workspace.chunkVelocityNormSquared.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumSpeedSquared = 0.0;
            double localDifferenceSquared = 0.0;
            double localNormSquared = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& normal = cellDirections[cellIndex];
                const core::Vector3Double rigidMotion = core::computeCrossProduct(angularVelocity, normal);
                const core::Vector3Double projected = core::subtractVectors(velocities[cellIndex], rigidMotion);
                velocities[cellIndex] = projected;
                localMaximumSpeedSquared =
                    std::max(localMaximumSpeedSquared, core::computeDotProduct(projected, projected));
                if (measureRelativeVelocityChange) {
                    const auto difference = core::subtractVectors(projected, previousVelocities[cellIndex]);
                    localDifferenceSquared += core::computeDotProduct(difference, difference);
                    localNormSquared += core::computeDotProduct(projected, projected);
                }
            }
            chunkMaximumSpeedSquared[chunkIndex] = localMaximumSpeedSquared;
            if (measureRelativeVelocityChange) {
                chunkDifferenceSquared[chunkIndex] = localDifferenceSquared;
                chunkNormSquared[chunkIndex] = localNormSquared;
            }
        });

    double globalMaximumSpeedSquared = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        globalMaximumSpeedSquared = std::max(globalMaximumSpeedSquared, chunkMaximumSpeedSquared[chunkIndex]);
    }
    constexpr double maximumSpeedSquared =
        maximumNumericalPlateSpeedMetersPerSecond * maximumNumericalPlateSpeedMetersPerSecond;
    if (globalMaximumSpeedSquared > maximumSpeedSquared) {
        const double uniformSpeedScale =
            maximumNumericalPlateSpeedMetersPerSecond / std::sqrt(globalMaximumSpeedSquared);
        planetColumns::dispatchDeterministicChunks(
            cellCount, adaptiveCellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                double localDifferenceSquared = 0.0;
                double localNormSquared = 0.0;
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const core::Vector3Double scaled = core::scaleVector(velocities[cellIndex], uniformSpeedScale);
                    velocities[cellIndex] = scaled;
                    if (measureRelativeVelocityChange) {
                        const auto difference = core::subtractVectors(scaled, previousVelocities[cellIndex]);
                        localDifferenceSquared += core::computeDotProduct(difference, difference);
                        localNormSquared += core::computeDotProduct(scaled, scaled);
                        previousVelocities[cellIndex] = scaled;
                    }
                }
                if (measureRelativeVelocityChange) {
                    chunkDifferenceSquared[chunkIndex] = localDifferenceSquared;
                    chunkNormSquared[chunkIndex] = localNormSquared;
                }
            });
    } else if (measureRelativeVelocityChange) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, adaptiveCellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    previousVelocities[cellIndex] = velocities[cellIndex];
                }
            });
    }

    if (!measureRelativeVelocityChange) {
        return 0.0;
    }
    double totalVelocityDifferenceSquared = 0.0;
    double totalVelocityNormSquared = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        totalVelocityDifferenceSquared += chunkDifferenceSquared[chunkIndex];
        totalVelocityNormSquared += chunkNormSquared[chunkIndex];
    }
    // Apply a physical 1e-13 m/s (~3.15 microns/yr) RMS floor to the relative velocity norm denominator so quiescent
    // or magma-ocean states with near-zero driving force converge promptly instead of chasing floating-point noise.
    constexpr double velocityNormFloorMetersPerSecond = 1.0e-13;
    const double minimumVelocityNormSquared =
        static_cast<double>(cellCount) * (velocityNormFloorMetersPerSecond * velocityNormFloorMetersPerSecond);
    const double effectiveVelocityNormSquared = std::max(totalVelocityNormSquared, minimumVelocityNormSquared);
    return effectiveVelocityNormSquared > 0.0 ? std::sqrt(totalVelocityDifferenceSquared / effectiveVelocityNormSquared)
                                              : 0.0;
}

void finalizePlateVelocityOutput(const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t adaptiveCellChunkSize,
                                 std::size_t cellChunkCount, std::uint32_t totalSolverIterations,
                                 std::uint32_t executedPicardIterations, double finalLinearRelativeResidual,
                                 double finalMaximumLogViscosityChange, double maximumTensileStressPascals,
                                 PlateVelocityWorkspace& workspace, PlateVelocitySolveOutput& output,
                                 core::WorkQueue* workQueue) {
    // 4. Gather maximum plate speed and exact per-cell CFL outflow/inflow flux rates in deterministic chunk order.
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    workspace.chunkMaximumSpeed.resize(cellChunkCount);
    workspace.chunkMaximumFluxRate.resize(cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumSpeed = 0.0;
            double localMaximumFluxRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double speed =
                    core::computeVectorLength(workspace.membraneWorkspace.displacementMeters[cellIndex]);
                localMaximumSpeed = std::max(localMaximumSpeed, speed);

                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double outflowAreaRate = 0.0;
                double inflowAreaRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double signedVelocity = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                                  workspace.edgeNormalVelocityMetersPerSecond[edgeIndex];
                    const double fluxAreaRate = signedVelocity * edgeMetricsPointer[edgeIndex].edgeLengthMeters;
                    if (fluxAreaRate > 0.0) {
                        outflowAreaRate += fluxAreaRate;
                    } else if (fluxAreaRate < 0.0) {
                        inflowAreaRate += -fluxAreaRate;
                    }
                }
                localMaximumFluxRate =
                    std::max(localMaximumFluxRate, std::max(outflowAreaRate, inflowAreaRate) * inverseArea);
            }
            workspace.chunkMaximumSpeed[chunkIndex] = localMaximumSpeed;
            workspace.chunkMaximumFluxRate[chunkIndex] = localMaximumFluxRate;
        });

    output.solverIterations = totalSolverIterations;
    output.picardIterations = executedPicardIterations;
    output.finalLinearRelativeResidual = finalLinearRelativeResidual;
    output.finalMaximumLogViscosityChange = finalMaximumLogViscosityChange;
    output.maximumTensileStressPascals = maximumTensileStressPascals;
    output.maximumPlateSpeedMetersPerSecond = 0.0;
    output.maximumCellFluxRatePerSecond = 0.0;
    output.plateVelocity3dMetersPerSecond.swap(workspace.membraneWorkspace.displacementMeters);
    output.edgeNormalVelocityMetersPerSecond.swap(workspace.edgeNormalVelocityMetersPerSecond);
    output.edgeConvergenceMetersPerSecond.swap(workspace.edgeConvergenceMetersPerSecond);
    output.edgeTectonicStrainRatePerSecond.swap(workspace.edgeStrainRatePerSecond);
    output.edgePlasticStrainRatePerSecond.swap(workspace.edgePlasticStrainRatePerSecond);
    output.edgeYieldFraction.swap(workspace.edgeEffectiveYieldFraction);
    output.edgeRiftOpeningFactor.swap(workspace.edgeRiftOpeningFactor);
    output.edgeEffectiveStressPascals.swap(workspace.edgeEffectiveStressPascals);
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        output.maximumPlateSpeedMetersPerSecond =
            std::max(output.maximumPlateSpeedMetersPerSecond, workspace.chunkMaximumSpeed[chunkIndex]);
        output.maximumCellFluxRatePerSecond =
            std::max(output.maximumCellFluxRatePerSecond, workspace.chunkMaximumFluxRate[chunkIndex]);
    }
}

} // namespace derivean::simulation::columnTectonics::detail
