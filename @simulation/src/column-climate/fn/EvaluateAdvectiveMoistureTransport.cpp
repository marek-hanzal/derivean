// Cohesive atmospheric moisture advection-diffusion solver (267 lines): assembles the column-diagonally-dominant
// M-matrix over sub-boiling columns, parallelizes warm-start scaling and multigrid BiCGSTAB, and closes H2O mass.
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/AdvectiveMoistureHelpers.hpp"
#include "column-climate/fn/BuildSparseVoronoiMultigrid.hpp"
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/fn/TopographicBarrierHelpers.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate {
namespace {

[[nodiscard]] double computeDeterministicAreaWeightedFluxSum(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                             std::span<const std::uint8_t> subBoilingMask,
                                                             std::span<const double> fluxPerSquareMeter,
                                                             core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkTotals(chunkCount, 0.0);
    double* totalPointer = chunkTotals.data();
    const bool useFullMask = subBoilingMask.empty();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (!useFullMask && subBoilingMask[index] == 0U) {
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const double localFlux = std::max(0.0, fluxPerSquareMeter[index]);
                world::accumulate(localSum, cellArea * localFlux);
            }
            totalPointer[chunkIndex] = world::combined(localSum);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(totalPointer, chunkCount));
}

} // namespace

AtmosphericMoistureTransportResult evaluateAdvectiveMoistureTransport(
    const planetColumns::PlanetColumns& columns, const TwoDimensionalSurfaceWindField& surfaceWindField,
    std::span<const double> bedrockElevationMeters, std::span<const std::uint8_t> subBoilingMask,
    std::span<const double> evaporativeMassFluxKilogramsPerSquareMeterPerSecond, core::WorkQueue* workQueue) {
    AtmosphericMoistureTransportResult result{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return result;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    core::WorkQueue* activeWorkQueue =
        (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells) ? workQueue : nullptr;
    result.columnPrecipitableWaterKilogramsPerSquareMeter.assign(cellCount, 0.0);
    result.grossPrecipitationRateKilogramsPerSquareMeterPerSecond.assign(cellCount, 0.0);
    if (evaporativeMassFluxKilogramsPerSquareMeterPerSecond.size() != cellCount ||
        (!subBoilingMask.empty() && subBoilingMask.size() != cellCount)) {
        return result;
    }

    const double totalEvaporationMassFlux = computeDeterministicAreaWeightedFluxSum(
        grid, subBoilingMask, evaporativeMassFluxKilogramsPerSquareMeterPerSecond, activeWorkQueue);
    result.totalEvaporationMassFluxKilogramsPerSecond = totalEvaporationMassFlux;
    if (!(totalEvaporationMassFlux > 0.0) || !std::isfinite(totalEvaporationMassFlux)) {
        result.totalEvaporationMassFluxKilogramsPerSecond = 0.0;
        return result;
    }

    const auto dualTopology = acquireVoronoiDualEdgeTopology(grid);
    const bool isotropicControl = columns.parameters.uniformInsolationControl || !columns.parameters.enableAtmosphere ||
                                  !(columns.atmosphere.surfacePressurePascals > 0.0);
    thread_local scratchMemory::ManagedThreadLocalScratch<detail::PreparedMoistureTransportFields>
        threadLocalPreparedScratch{};
    auto& prepared = threadLocalPreparedScratch.get();
    detail::prepareMoistureTransportFields(columns, *dualTopology, surfaceWindField, bedrockElevationMeters,
                                           subBoilingMask, isotropicControl, prepared, activeWorkQueue);
    result.hasActiveStomatalRecycling = prepared.hasActiveStomatalRecycling;

    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const bool useFullMask = subBoilingMask.empty();
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    // In isotropic control (u_moist = 0), total horizontal dispersion collapses to Trenberth (1998) L_moist = 2,500 km.
    const double effectiveMoistureDiffusivitySquareMetersPerSecond =
        isotropicControl ? ((columnHydrosphere::atmosphericMoistureTransportLengthMeters *
                             columnHydrosphere::atmosphericMoistureTransportLengthMeters) /
                            atmosphericMoistureResidenceTimeSeconds)
                         : atmosphericMoistureDiffusivitySquareMetersPerSecond;

    // Assemble the exact column-diagonally-dominant M-matrix system over active sub-boiling cells:
    //   M_{ii} = A_i * lambda_i + sum_{active e} (K * L_e / d_e + max(outward_e, 0)) > 0
    //   M_{ij} = -(K * L_e / d_e + max(-outward_e, 0)) <= 0
    // Every active column j satisfies sum_i M_{ij} == A_j * lambda_j identically, even for strongly divergent winds.
    thread_local scratchMemory::ManagedThreadLocalScratch<SparseVoronoiLinearSystem> threadLocalMoistureSystemScratch{};
    auto& moistureSystem = threadLocalMoistureSystemScratch.get();
    moistureSystem.rows.resize(cellCount);
    moistureSystem.rightHandSide.assign(cellCount, 0.0);

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, activeWorkQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                auto& row = moistureSystem.rows[index];
                if (!useFullMask && subBoilingMask[index] == 0U) {
                    row.diagonalWeight = 1.0;
                    row.neighborCount = 0U;
                    moistureSystem.rightHandSide[index] = 0.0;
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                double diagonalSum = cellArea * prepared.netRainoutRatePerSecond[index];
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                std::uint8_t activeSlotCount = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                    const auto& edge = grid.edges[edgeIndex];
                    const std::uint32_t neighborIndex =
                        (edge.firstCellIndex == index) ? edge.secondCellIndex : edge.firstCellIndex;
                    if (!useFullMask && subBoilingMask[neighborIndex] == 0U) {
                        continue;
                    }
                    const auto& dualEdge = dualTopology->edges[edgeIndex];
                    const double barrierAttenuation = detail::evaluateMoistureTopographicBarrierAttenuation(
                        prepared.airSurfaceElevationMeters[edge.firstCellIndex],
                        prepared.airSurfaceElevationMeters[edge.secondCellIndex], prepared.seaLevelReferenceMeters,
                        isotropicControl);
                    const double edgeDiffusivitySquareMetersPerSecond =
                        isotropicControl ? effectiveMoistureDiffusivitySquareMetersPerSecond
                                         : (atmosphericMoistureDiffusivitySquareMetersPerSecond *
                                            dualEdge.baroclinicEdgeDiffusivityScale * barrierAttenuation);
                    const double diffusiveConductance =
                        edgeDiffusivitySquareMetersPerSecond * dualEdge.edgeLengthOverCenterDistance;
                    const double edgeLengthMeters = edge.edgeArcRadians * planetRadiusMeters;
                    const double outwardAdvectiveFlux = static_cast<double>(grid.cellIncidentEdgeSigns[index][slot]) *
                                                        prepared.edgeNormalMoistureVelocityMetersPerSecond[edgeIndex] *
                                                        edgeLengthMeters;
                    diagonalSum += diffusiveConductance + std::max(outwardAdvectiveFlux, 0.0);
                    row.neighborCellIndices[activeSlotCount] = neighborIndex;
                    row.offDiagonalWeights[activeSlotCount] =
                        -diffusiveConductance + std::min(outwardAdvectiveFlux, 0.0);
                    ++activeSlotCount;
                }
                row.neighborCount = activeSlotCount;
                row.diagonalWeight = diagonalSum;
                moistureSystem.rightHandSide[index] =
                    cellArea * std::max(0.0, evaporativeMassFluxKilogramsPerSquareMeterPerSecond[index]);
            }
        });

    bool hasMoistureWarmStart = false;
    if (columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.size() == cellCount) {
        const float* warmStartData = columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.data();
        const std::size_t warmChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
        planetColumns::DeterministicChunkBuffer<double> chunkWarmSums(warmChunkCount, 0.0);
        double* warmSumPointer = chunkWarmSums.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, activeWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localNetSinkSum{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    if (!useFullMask && subBoilingMask[index] == 0U) {
                        continue;
                    }
                    const float candidate = warmStartData[index];
                    if (std::isfinite(candidate) && candidate > 0.0F) {
                        world::accumulate(localNetSinkSum, std::max(grid.cellAreasSquareMeters[index], 0.0) *
                                                               prepared.netRainoutRatePerSecond[index] *
                                                               static_cast<double>(candidate));
                    }
                }
                warmSumPointer[chunkIndex] = world::combined(localNetSinkSum);
            });
        const double warmStartNetSink = planetColumns::sumDeterministicChunkTotals(chunkWarmSums.span());
        const double scaleFactor = (warmStartNetSink > 0.0 && std::isfinite(warmStartNetSink))
                                       ? (totalEvaporationMassFlux / warmStartNetSink)
                                       : 0.0;
        if (std::isfinite(scaleFactor) && scaleFactor > 0.0) {
            double* precipitableWaterOut = result.columnPrecipitableWaterKilogramsPerSquareMeter.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, cellChunkSize, activeWorkQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                        const float candidate = warmStartData[index];
                        if ((useFullMask || subBoilingMask[index] != 0U) && std::isfinite(candidate) &&
                            candidate > 0.0F) {
                            precipitableWaterOut[index] = static_cast<double>(candidate) * scaleFactor;
                        }
                    }
                });
            hasMoistureWarmStart = true;
        }
    }

    thread_local scratchMemory::ManagedThreadLocalScratch<SparseVoronoiMultigridHierarchy>
        threadLocalMoistureMultigridScratch{};
    auto& threadLocalMoistureMultigrid = threadLocalMoistureMultigridScratch.get();
    const bool hasMultigrid = buildSparseVoronoiMultigridHierarchy(
        moistureSystem, grid.subdivisionLevel, threadLocalMoistureMultigrid, 1.0, {}, activeWorkQueue);
    static_cast<void>(solveSparseVoronoiLinearSystem(
        moistureSystem, result.columnPrecipitableWaterKilogramsPerSquareMeter, hasMoistureWarmStart, activeWorkQueue,
        detail::moistureTransportSolverRelativeTolerance, detail::moistureTransportSolverMaximumIterations,
        hasMultigrid ? &threadLocalMoistureMultigrid : nullptr));

    scratchMemory::ScopedPooledVector<double> netPrecipitationRateScratch(cellCount);
    auto& netPrecipitationRate = netPrecipitationRateScratch.get();
    netPrecipitationRate.assign(cellCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, activeWorkQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (!useFullMask && subBoilingMask[index] == 0U) {
                    result.columnPrecipitableWaterKilogramsPerSquareMeter[index] = 0.0;
                    result.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[index] = 0.0;
                    netPrecipitationRate[index] = 0.0;
                    continue;
                }
                const double rawPrecipitableWater = result.columnPrecipitableWaterKilogramsPerSquareMeter[index];
                const double clampedPrecipitableWater =
                    std::isfinite(rawPrecipitableWater) ? std::max(0.0, rawPrecipitableWater) : 0.0;
                result.columnPrecipitableWaterKilogramsPerSquareMeter[index] = clampedPrecipitableWater;
                result.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[index] =
                    prepared.rainoutRatePerSecond[index] * clampedPrecipitableWater;
                netPrecipitationRate[index] = prepared.netRainoutRatePerSecond[index] * clampedPrecipitableWater;
            }
        });

    // Conservation balance holds strictly on net atmospheric sink sum(A_i * lambda_net_i * W_i) == sum(A_i * E_i);
    // stomatal ET recycling over vegetated land raises gross inland precipitation while conserving 100% of H2O.
    const double rawTotalNetPrecipitationMassFlux =
        computeDeterministicAreaWeightedFluxSum(grid, subBoilingMask, netPrecipitationRate, activeWorkQueue);
    result.relativeMassConservationError =
        std::abs(rawTotalNetPrecipitationMassFlux - totalEvaporationMassFlux) / totalEvaporationMassFlux;

    if (rawTotalNetPrecipitationMassFlux > 0.0 && std::isfinite(rawTotalNetPrecipitationMassFlux)) {
        const double conservationScale = totalEvaporationMassFlux / rawTotalNetPrecipitationMassFlux;
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, activeWorkQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    if (!useFullMask && subBoilingMask[index] == 0U) {
                        continue;
                    }
                    result.columnPrecipitableWaterKilogramsPerSquareMeter[index] *= conservationScale;
                    result.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[index] *= conservationScale;
                }
            });
        result.totalPrecipitationMassFluxKilogramsPerSecond = computeDeterministicAreaWeightedFluxSum(
            grid, subBoilingMask, result.grossPrecipitationRateKilogramsPerSquareMeterPerSecond, activeWorkQueue);
    }
    return result;
}

} // namespace derivean::simulation::columnClimate
