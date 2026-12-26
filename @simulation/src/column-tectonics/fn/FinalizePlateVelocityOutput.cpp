#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/NoNetRotationProjection.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

double clampProjectAndMeasurePicardVelocityChange(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                  std::size_t adaptiveCellChunkSize, std::size_t cellChunkCount,
                                                  bool measureRelativeVelocityChange, PlateVelocityWorkspace& workspace,
                                                  core::WorkQueue* workQueue) {
    // Fused CFL speed clamp + exact area-weighted NNR angular momentum reduction (Pass 1) and NNR subtraction +
    // Picard relative velocity change measurement (Pass 2): halves full-grid passes and WorkQueue barriers per Picard
    // step while staying 100% bitwise identical to separate clamp + NNR + norm passes.
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto cachedInertia = acquireCachedAreaRigidInertia(grid);
    const double* cellAreas = grid.cellAreasSquareMeters.data();
    const auto* cellDirections = grid.cellDirections.data();
    auto* velocities = workspace.membraneWorkspace.displacementMeters.data();

    planetColumns::DeterministicChunkBuffer<std::array<double, 3U>> chunkMomentsBuffer(cellChunkCount,
                                                                                       std::array<double, 3U>{});
    auto* chunkMoments = chunkMomentsBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::array<world::CompensatedSum, 3U> localSums{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                core::Vector3Double velocity = velocities[cellIndex];
                const double speedSquared = core::computeDotProduct(velocity, velocity);
                constexpr double maximumSpeedSquared =
                    maximumNumericalPlateSpeedMetersPerSecond * maximumNumericalPlateSpeedMetersPerSecond;
                if (speedSquared > maximumSpeedSquared) {
                    velocity = core::scaleVector(velocity,
                                                 maximumNumericalPlateSpeedMetersPerSecond / std::sqrt(speedSquared));
                    velocities[cellIndex] = velocity;
                }
                const double weight = cellAreas[cellIndex];
                if (weight > 0.0) {
                    const core::Vector3Double cross = core::computeCrossProduct(cellDirections[cellIndex], velocity);
                    world::accumulate(localSums[0U], weight * cross.coordinateX);
                    world::accumulate(localSums[1U], weight * cross.coordinateY);
                    world::accumulate(localSums[2U], weight * cross.coordinateZ);
                }
            }
            chunkMoments[chunkIndex] = {world::combined(localSums[0U]), world::combined(localSums[1U]),
                                        world::combined(localSums[2U])};
        });

    std::array<world::CompensatedSum, 3U> totalMoments{};
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        world::accumulate(totalMoments[0U], chunkMoments[chunkIndex][0U]);
        world::accumulate(totalMoments[1U], chunkMoments[chunkIndex][1U]);
        world::accumulate(totalMoments[2U], chunkMoments[chunkIndex][2U]);
    }
    const core::Vector3Double netAngularMomentum{
        world::combined(totalMoments[0U]),
        world::combined(totalMoments[1U]),
        world::combined(totalMoments[2U]),
    };
    const core::Vector3Double angularVelocity =
        solveSymmetricRigidInertiaSystem(cachedInertia->inertiaUpperTriangle, netAngularMomentum);

    auto* previousVelocities = workspace.previousPicardVelocity.data();
    double* chunkDifferenceSquared = workspace.chunkVelocityDifferenceSquared.data();
    double* chunkNormSquared = workspace.chunkVelocityNormSquared.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localDifferenceSquared = 0.0;
            double localNormSquared = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& normal = cellDirections[cellIndex];
                const core::Vector3Double rigidMotion = core::computeCrossProduct(angularVelocity, normal);
                const core::Vector3Double projected = core::subtractVectors(velocities[cellIndex], rigidMotion);
                velocities[cellIndex] = projected;
                if (measureRelativeVelocityChange) {
                    const auto difference = core::subtractVectors(projected, previousVelocities[cellIndex]);
                    localDifferenceSquared += core::computeDotProduct(difference, difference);
                    localNormSquared += core::computeDotProduct(projected, projected);
                    previousVelocities[cellIndex] = projected;
                }
            }
            if (measureRelativeVelocityChange) {
                chunkDifferenceSquared[chunkIndex] = localDifferenceSquared;
                chunkNormSquared[chunkIndex] = localNormSquared;
            }
        });

    if (!measureRelativeVelocityChange) {
        return 0.0;
    }
    double totalVelocityDifferenceSquared = 0.0;
    double totalVelocityNormSquared = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        totalVelocityDifferenceSquared += chunkDifferenceSquared[chunkIndex];
        totalVelocityNormSquared += chunkNormSquared[chunkIndex];
    }
    return totalVelocityNormSquared > 0.0 ? std::sqrt(totalVelocityDifferenceSquared / totalVelocityNormSquared) : 0.0;
}

void finalizePlateVelocityOutput(const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t adaptiveCellChunkSize,
                                 std::size_t cellChunkCount, std::uint32_t totalSolverIterations,
                                 double finalLinearRelativeResidual, double finalMaximumLogViscosityChange,
                                 double maximumTensileStressPascals, PlateVelocityWorkspace& workspace,
                                 PlateVelocitySolveOutput& output, core::WorkQueue* workQueue) {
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
    output.finalLinearRelativeResidual = finalLinearRelativeResidual;
    output.finalMaximumLogViscosityChange = finalMaximumLogViscosityChange;
    output.maximumTensileStressPascals = maximumTensileStressPascals;
    output.maximumPlateSpeedMetersPerSecond = 0.0;
    output.maximumCellFluxRatePerSecond = 0.0;
    output.plateVelocity3dMetersPerSecond.swap(workspace.membraneWorkspace.displacementMeters);
    output.edgeNormalVelocityMetersPerSecond.swap(workspace.edgeNormalVelocityMetersPerSecond);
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
