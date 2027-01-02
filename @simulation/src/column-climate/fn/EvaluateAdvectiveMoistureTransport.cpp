// Cohesive atmospheric moisture advection-diffusion solver (359 lines): assembles the 64B-aligned SoA M-matrix over
// sub-boiling columns, runs Highway SIMD warm-start and multigrid BiCGSTAB, and closes H2O mass in two fused SIMD
// passes without temporary net-precipitation buffer allocations (see docs/credits.md: Google Highway).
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
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <hwy/highway.h>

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
    const double* cellAreas = grid.cellAreasSquareMeters.data();
    const double* fluxData = fluxPerSquareMeter.data();
    const std::uint8_t* maskData = subBoilingMask.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto zero = highway::Zero(doubleTag);
            world::CompensatedSum localSum{};
            planetColumns::HighwayCompensatedAccumulator sumAccumulator(doubleTag);
            std::size_t index = beginIndex;
            if (useFullMask && laneCount <= 16U) {
                for (; index + laneCount <= endIndex; index += laneCount) {
                    const auto area = highway::Max(zero, highway::LoadU(doubleTag, cellAreas + index));
                    const auto flux = highway::Max(zero, highway::LoadU(doubleTag, fluxData + index));
                    sumAccumulator.accumulate(highway::Mul(area, flux));
                }
                sumAccumulator.flushInto(localSum);
            }
            for (; index < endIndex; ++index) {
                if (!useFullMask && maskData[index] == 0U) {
                    continue;
                }
                const double cellArea = std::max(cellAreas[index], 0.0);
                const double localFlux = std::max(0.0, fluxData[index]);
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
    scratchMemory::ScopedPooledWorkspace<detail::PreparedMoistureTransportFields> pooledPreparedFields(
        prepared, cellCount, grid.edges.size());
    detail::prepareMoistureTransportFields(columns, *dualTopology, surfaceWindField, bedrockElevationMeters,
                                           subBoilingMask, isotropicControl, prepared, activeWorkQueue);
    result.hasActiveStomatalRecycling = prepared.hasActiveStomatalRecycling;

    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const bool useFullMask = subBoilingMask.empty();
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    // In isotropic control (u_moist = 0), total horizontal dispersion collapses to Trenberth (1998) L_moist = 2,500 km.
    const double effectiveMoistureDiffusivitySquareMetersPerSecond =
        isotropicControl ? ((columnHydrosphere::atmosphericMoistureTransportLengthMeters *
                             columnHydrosphere::atmosphericMoistureTransportLengthMeters) /
                            atmosphericMoistureResidenceTimeSeconds)
                         : atmosphericMoistureDiffusivitySquareMetersPerSecond;

    // Assemble the exact column-diagonally-dominant 64B-aligned SoA M-matrix system over active sub-boiling cells:
    //   M_{ii} = A_i * lambda_i + sum_{active e} (K * L_e / d_e + max(outward_e, 0)) > 0
    //   M_{ij} = -(K * L_e / d_e + max(-outward_e, 0)) <= 0
    thread_local scratchMemory::ManagedThreadLocalScratch<SparseVoronoiLinearSystem> threadLocalMoistureSystemScratch{};
    auto& moistureSystem = threadLocalMoistureSystemScratch.get();

    struct ScopedMoistureSystemScalars final {
        SparseVoronoiLinearSystem& system;

        ~ScopedMoistureSystemScalars() noexcept {
            scratchMemory::returnPooledVector(system.diagonalWeights);
            scratchMemory::returnPooledVector(system.rightHandSide);
        }
    };

    scratchMemory::borrowPooledVector(moistureSystem.diagonalWeights, cellCount);
    scratchMemory::borrowPooledVector(moistureSystem.rightHandSide, cellCount);
    const ScopedMoistureSystemScalars pooledMoistureSystemScalars{moistureSystem};
    moistureSystem.resize(cellCount);

    const auto* edgesData = grid.edges.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, activeWorkQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (index + voronoiLargeEdgeGatherPrefetchLookahead < endIndex) {
                    const std::size_t lookaheadIndex = index + voronoiLargeEdgeGatherPrefetchLookahead;
                    if (useFullMask || subBoilingMask[lookaheadIndex] != 0U) {
                        prefetchCellIncidentLargeEdgesLowLocality(grid, lookaheadIndex, edgesData);
                    }
                }
                if (!useFullMask && subBoilingMask[index] == 0U) {
                    moistureSystem.clearInactiveRow(index);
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
                    auto& row = moistureSystem.offDiagonalRows[index];
                    row.neighborCellIndices[activeSlotCount] = neighborIndex;
                    row.offDiagonalWeights[activeSlotCount] =
                        -diffusiveConductance + std::min(outwardAdvectiveFlux, 0.0);
                    ++activeSlotCount;
                }
                moistureSystem.neighborCounts[index] = activeSlotCount;
                moistureSystem.padUnusedNeighborSlots(index, activeSlotCount);
                moistureSystem.diagonalWeights[index] = diagonalSum;
                moistureSystem.rightHandSide[index] =
                    cellArea * std::max(0.0, evaporativeMassFluxKilogramsPerSquareMeterPerSecond[index]);
            }
        });

    bool hasMoistureWarmStart = false;
    if (columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.size() == cellCount) {
        const float* warmStartData = columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.data();
        planetColumns::DeterministicChunkBuffer<double> chunkWarmSums(cellChunkCount, 0.0);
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

    // Fused Pass 1: clamp precipitable water, compute gross precipitation, and accumulate net atmospheric sink flux
    // directly without allocating or streaming a temporary netPrecipitationRate vector.
    planetColumns::DeterministicChunkBuffer<double> chunkFluxTotals(cellChunkCount, 0.0);
    double* fluxTotalPointer = chunkFluxTotals.data();
    const double* cellAreas = grid.cellAreasSquareMeters.data();
    const double* rainoutData = prepared.rainoutRatePerSecond.data();
    const double* netRainoutData = prepared.netRainoutRatePerSecond.data();
    double* precipitableWaterData = result.columnPrecipitableWaterKilogramsPerSquareMeter.data();
    double* grossPrecipitationData = result.grossPrecipitationRateKilogramsPerSquareMeterPerSecond.data();
    const std::uint8_t* maskData = subBoilingMask.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, activeWorkQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto zero = highway::Zero(doubleTag);
            world::CompensatedSum localNetFluxSum{};
            planetColumns::HighwayCompensatedAccumulator netFluxAccumulator(doubleTag);
            std::size_t index = beginIndex;
            if (useFullMask && laneCount <= 16U) {
                for (; index + laneCount <= endIndex; index += laneCount) {
                    const auto rawWater = highway::LoadU(doubleTag, precipitableWaterData + index);
                    const auto clampedWater =
                        highway::IfThenElseZero(highway::IsFinite(rawWater), highway::Max(zero, rawWater));
                    highway::StoreU(clampedWater, doubleTag, precipitableWaterData + index);
                    highway::StoreU(highway::Mul(highway::LoadU(doubleTag, rainoutData + index), clampedWater),
                                    doubleTag, grossPrecipitationData + index);
                    const auto area = highway::Max(zero, highway::LoadU(doubleTag, cellAreas + index));
                    const auto netFlux = highway::Max(
                        zero, highway::Mul(highway::LoadU(doubleTag, netRainoutData + index), clampedWater));
                    netFluxAccumulator.accumulate(highway::Mul(area, netFlux));
                }
                netFluxAccumulator.flushInto(localNetFluxSum);
            }
            for (; index < endIndex; ++index) {
                if (!useFullMask && maskData[index] == 0U) {
                    precipitableWaterData[index] = 0.0;
                    grossPrecipitationData[index] = 0.0;
                    continue;
                }
                const double rawPrecipitableWater = precipitableWaterData[index];
                const double clampedPrecipitableWater =
                    std::isfinite(rawPrecipitableWater) ? std::max(0.0, rawPrecipitableWater) : 0.0;
                precipitableWaterData[index] = clampedPrecipitableWater;
                grossPrecipitationData[index] = rainoutData[index] * clampedPrecipitableWater;
                const double netRate = std::max(0.0, netRainoutData[index] * clampedPrecipitableWater);
                world::accumulate(localNetFluxSum, std::max(cellAreas[index], 0.0) * netRate);
            }
            fluxTotalPointer[chunkIndex] = world::combined(localNetFluxSum);
        });

    const double rawTotalNetPrecipitationMassFlux = planetColumns::sumDeterministicChunkTotals(chunkFluxTotals.span());
    result.relativeMassConservationError =
        std::abs(rawTotalNetPrecipitationMassFlux - totalEvaporationMassFlux) / totalEvaporationMassFlux;

    // Fused Pass 2: apply conservation closure scaling and accumulate total gross precipitation flux in one pass.
    if (rawTotalNetPrecipitationMassFlux > 0.0 && std::isfinite(rawTotalNetPrecipitationMassFlux)) {
        const double conservationScale = totalEvaporationMassFlux / rawTotalNetPrecipitationMassFlux;
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, activeWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                namespace highway = hwy::HWY_NAMESPACE;
                const highway::ScalableTag<double> doubleTag;
                const std::size_t laneCount = highway::Lanes(doubleTag);
                const auto zero = highway::Zero(doubleTag);
                const auto scaleVector = highway::Set(doubleTag, conservationScale);
                world::CompensatedSum localGrossFluxSum{};
                planetColumns::HighwayCompensatedAccumulator grossFluxAccumulator(doubleTag);
                std::size_t index = beginIndex;
                if (useFullMask && laneCount <= 16U) {
                    for (; index + laneCount <= endIndex; index += laneCount) {
                        const auto scaledWater =
                            highway::Mul(highway::LoadU(doubleTag, precipitableWaterData + index), scaleVector);
                        const auto scaledGross =
                            highway::Mul(highway::LoadU(doubleTag, grossPrecipitationData + index), scaleVector);
                        highway::StoreU(scaledWater, doubleTag, precipitableWaterData + index);
                        highway::StoreU(scaledGross, doubleTag, grossPrecipitationData + index);
                        const auto area = highway::Max(zero, highway::LoadU(doubleTag, cellAreas + index));
                        grossFluxAccumulator.accumulate(highway::Mul(area, highway::Max(zero, scaledGross)));
                    }
                    grossFluxAccumulator.flushInto(localGrossFluxSum);
                }
                for (; index < endIndex; ++index) {
                    if (!useFullMask && maskData[index] == 0U) {
                        continue;
                    }
                    precipitableWaterData[index] *= conservationScale;
                    const double scaledGross = grossPrecipitationData[index] * conservationScale;
                    grossPrecipitationData[index] = scaledGross;
                    world::accumulate(localGrossFluxSum, std::max(cellAreas[index], 0.0) * std::max(0.0, scaledGross));
                }
                fluxTotalPointer[chunkIndex] = world::combined(localGrossFluxSum);
            });
        result.totalPrecipitationMassFluxKilogramsPerSecond =
            planetColumns::sumDeterministicChunkTotals(chunkFluxTotals.span());
    }
    return result;
}

} // namespace derivean::simulation::columnClimate
