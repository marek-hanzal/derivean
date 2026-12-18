// Cohesive implicit backward-Euler Bingham topographic spreading solver (271 lines): active-set SPD M-matrix
// formulation solved via reusable spherical geometric multigrid PCG with exact conservative edge-volume output and
// 1T == NT bitwise determinism.
#include "crustal-tectonics/fn/SolveImplicitCrustalSpreading.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/SolveScalarMultigridSystem.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr std::uint32_t maximumActiveSetIterations = 6U;
constexpr std::uint32_t maximumLinearSolverIterations = 96U;
constexpr double intermediateLinearSolverRelativeTolerance = 1.0e-5;
constexpr double finalLinearSolverRelativeTolerance = 1.0e-10;
constexpr std::size_t parallelSpreadingChunkSize = 4096U;
constexpr std::size_t parallelSpreadingDispatchThreshold = 16384U;

template <typename Callback>
void dispatchSpreadingChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (count + parallelSpreadingChunkSize - 1U) / parallelSpreadingChunkSize);
    if (workQueue != nullptr && count >= parallelSpreadingDispatchThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * parallelSpreadingChunkSize;
            const std::size_t end = std::min(begin + parallelSpreadingChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * parallelSpreadingChunkSize;
            const std::size_t end = std::min(begin + parallelSpreadingChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

} // namespace

std::expected<void, std::string> solveImplicitBinghamCrustalSpreading(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CrustalTransportNetwork& network,
    std::span<const double> currentRadiiMeters, std::span<const double> columnSurfaceAreasSquareMeters,
    std::span<const double> inverseSurfaceAreasPerSquareMeter, double substepDurationSeconds,
    std::span<double> plannedEdgeVolumesOut, core::WorkQueue* workQueue) {
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::size_t edgeCount = network.edges.size();
    if (currentRadiiMeters.size() != columnCount || columnSurfaceAreasSquareMeters.size() != columnCount ||
        inverseSurfaceAreasPerSquareMeter.size() != columnCount || plannedEdgeVolumesOut.size() < edgeCount) {
        return std::unexpected("Implicit crustal spreading received inconsistent buffer dimensions");
    }

    std::vector<double> basalVolumes(edgeCount, 0.0);
    std::vector<double> provisionalRadii(currentRadiiMeters.begin(), currentRadiiMeters.end());
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = network.edges[edgeIndex];
        const double radiusDifference = currentRadiiMeters[edge.firstColumn] - currentRadiiMeters[edge.secondColumn];
        const double basalVolume =
            substepDurationSeconds * computeBasalCrustalEdgeFluxCubicMetersPerSecond(edge, radiusDifference);
        basalVolumes[edgeIndex] = basalVolume;
        provisionalRadii[edge.firstColumn] -= basalVolume * inverseSurfaceAreasPerSquareMeter[edge.firstColumn];
        provisionalRadii[edge.secondColumn] += basalVolume * inverseSurfaceAreasPerSquareMeter[edge.secondColumn];
    }

    world::CompensatedSum weightedRadiusSum{};
    world::CompensatedSum totalAreaSum{};
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        world::accumulate(weightedRadiusSum, columnSurfaceAreasSquareMeters[column] * provisionalRadii[column]);
        world::accumulate(totalAreaSum, columnSurfaceAreasSquareMeters[column]);
    }
    const double totalArea = world::combined(totalAreaSum);
    const double meanProvisionalRadius = totalArea > 0.0 ? (world::combined(weightedRadiusSum) / totalArea) : 0.0;

    std::vector<double> provisionalOffsets(columnCount, 0.0);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        provisionalOffsets[column] = provisionalRadii[column] - meanProvisionalRadius;
    }

    std::vector<std::size_t> rowOffsets(static_cast<std::size_t>(columnCount) + 1U, 0U);
    for (const auto& edge : network.edges) {
        ++rowOffsets[static_cast<std::size_t>(edge.firstColumn) + 1U];
        ++rowOffsets[static_cast<std::size_t>(edge.secondColumn) + 1U];
    }
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        rowOffsets[static_cast<std::size_t>(column) + 1U] += rowOffsets[column];
    }
    const std::size_t entryCount = rowOffsets.back();
    std::vector<std::uint32_t> neighborCells(entryCount, 0U);
    std::vector<std::uint32_t> neighborEdgeIndices(entryCount, 0U);
    std::vector<std::size_t> writeCursors(rowOffsets.begin(), rowOffsets.end());
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = network.edges[edgeIndex];
        const std::size_t firstSlot = writeCursors[edge.firstColumn]++;
        neighborCells[firstSlot] = edge.secondColumn;
        neighborEdgeIndices[firstSlot] = static_cast<std::uint32_t>(edgeIndex);
        const std::size_t secondSlot = writeCursors[edge.secondColumn]++;
        neighborCells[secondSlot] = edge.firstColumn;
        neighborEdgeIndices[secondSlot] = static_cast<std::uint32_t>(edgeIndex);
    }
    dispatchSpreadingChunks(columnCount, workQueue,
                            [&](std::size_t /*chunkIndex*/, std::size_t beginColumn, std::size_t endColumn) noexcept {
                                for (std::size_t column = beginColumn; column < endColumn; ++column) {
                                    const std::size_t begin = rowOffsets[column];
                                    const std::size_t end = rowOffsets[column + 1U];
                                    for (std::size_t cursor = begin + 1U; cursor < end; ++cursor) {
                                        const std::uint32_t keyNeighbor = neighborCells[cursor];
                                        const std::uint32_t keyEdge = neighborEdgeIndices[cursor];
                                        std::size_t position = cursor;
                                        while (position > begin && neighborCells[position - 1U] > keyNeighbor) {
                                            neighborCells[position] = neighborCells[position - 1U];
                                            neighborEdgeIndices[position] = neighborEdgeIndices[position - 1U];
                                            --position;
                                        }
                                        neighborCells[position] = keyNeighbor;
                                        neighborEdgeIndices[position] = keyEdge;
                                    }
                                }
                            });

    std::vector<double> edgeConductances(edgeCount, 0.0);
    std::vector<double> edgeYieldHeights(edgeCount, 0.0);
    dispatchSpreadingChunks(edgeCount, workQueue,
                            [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
                                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                                    const auto& edge = network.edges[edgeIndex];
                                    if (edge.spreadingMobilityCubicMetersPerPascalSecond > 0.0 &&
                                        edge.surfaceGravityStressFactorPascalsPerMeter > 0.0) {
                                        edgeConductances[edgeIndex] = substepDurationSeconds *
                                                                      edge.spreadingMobilityCubicMetersPerPascalSecond *
                                                                      edge.surfaceGravityStressFactorPascalsPerMeter;
                                        const double spreadingYieldPressure = edge.spreadingYieldPressurePascals > 0.0
                                                                                  ? edge.spreadingYieldPressurePascals
                                                                                  : edge.edgeYieldStressPascals;
                                        edgeYieldHeights[edgeIndex] =
                                            spreadingYieldPressure / edge.surfaceGravityStressFactorPascalsPerMeter;
                                    }
                                }
                            });

    std::vector<double> currentOffsets = provisionalOffsets;
    std::vector<std::int8_t> activeSigns(edgeCount, 0);
    std::vector<std::int8_t> previousActiveSigns(edgeCount, 0);
    std::vector<std::int8_t> hierarchyBuiltActiveSigns(edgeCount, 0);
    std::vector<double> diagonalEntries(columnCount, 0.0);
    std::vector<double> neighborConductances(entryCount, 0.0);
    std::vector<double> rightHandSide(columnCount, 0.0);
    sphericalMultigrid::ScalarConjugateGradientWorkspace conjugateGradientWorkspace{};
    std::size_t hierarchyBuiltActiveCount = 0U;
    std::uint32_t lastLinearIterations = 0U;
    double lastSolvedTolerance = 1.0;

    for (std::uint32_t activeIteration = 0U; activeIteration < maximumActiveSetIterations; ++activeIteration) {
        dispatchSpreadingChunks(
            edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    std::int8_t nextSign = 0;
                    if (edgeConductances[edgeIndex] > 0.0) {
                        const auto& edge = network.edges[edgeIndex];
                        const double difference = currentOffsets[edge.firstColumn] - currentOffsets[edge.secondColumn];
                        if (std::abs(difference) > edgeYieldHeights[edgeIndex]) {
                            nextSign = difference >= 0.0 ? 1 : -1;
                        }
                    }
                    activeSigns[edgeIndex] = nextSign;
                }
            });

        const auto signSummary = sphericalMultigrid::summarizeActiveSetSignTransition(
            activeSigns, previousActiveSigns, hierarchyBuiltActiveSigns, workQueue);
        const std::size_t activeCount = signSummary.activeEdgeCount;
        const std::size_t previousDiffCount = signSummary.changedFromPreviousCount;
        const std::size_t hierarchyDiffCount = signSummary.changedFromHierarchyCount;

        const bool activeSetConverged = (activeIteration > 0U && previousDiffCount == 0U);
        if (activeSetConverged && lastSolvedTolerance <= finalLinearSolverRelativeTolerance) {
            break;
        }
        if (activeCount == 0U) {
            currentOffsets = provisionalOffsets;
            break;
        }
        previousActiveSigns = activeSigns;

        dispatchSpreadingChunks(
            columnCount, workQueue,
            [&](std::size_t /*chunkIndex*/, std::size_t beginColumn, std::size_t endColumn) noexcept {
                for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
                    const auto column = static_cast<std::uint32_t>(columnIndex);
                    const std::size_t begin = rowOffsets[column];
                    const std::size_t end = rowOffsets[column + 1U];
                    world::CompensatedSum conductanceSum{};
                    world::CompensatedSum yieldOffsetSum{};
                    for (std::size_t slot = begin; slot < end; ++slot) {
                        const std::uint32_t edgeIndex = neighborEdgeIndices[slot];
                        const std::int8_t sign = activeSigns[edgeIndex];
                        if (sign == 0) {
                            neighborConductances[slot] = 0.0;
                            continue;
                        }
                        const double conductance = edgeConductances[edgeIndex];
                        neighborConductances[slot] = conductance;
                        world::accumulate(conductanceSum, conductance);
                        const auto& edge = network.edges[edgeIndex];
                        const double rowSign =
                            (edge.firstColumn == column) ? static_cast<double>(sign) : -static_cast<double>(sign);
                        world::accumulate(yieldOffsetSum, rowSign * conductance * edgeYieldHeights[edgeIndex]);
                    }
                    diagonalEntries[column] = columnSurfaceAreasSquareMeters[column] + world::combined(conductanceSum);
                    rightHandSide[column] = columnSurfaceAreasSquareMeters[column] * provisionalOffsets[column] +
                                            world::combined(yieldOffsetSum);
                }
            });

        const sphericalMultigrid::ScalarMatrixView matrixView{
            .cellCount = columnCount,
            .columnCount = columnCount,
            .radialLayerCount = 1U,
            .hasCentralCore = false,
            .conductanceScale = 1.0,
            .diagonalEntries = diagonalEntries,
            .rowOffsets = rowOffsets,
            .neighborCells = neighborCells,
            .neighborConductances = neighborConductances,
        };
        const bool isFinalTightSolve = activeSetConverged || (activeIteration + 1U == maximumActiveSetIterations);
        const double iterationTolerance =
            isFinalTightSolve ? finalLinearSolverRelativeTolerance : intermediateLinearSolverRelativeTolerance;
        const bool rebuildHierarchy = !conjugateGradientWorkspace.multigridHierarchy.has_value() ||
                                      lastLinearIterations >= 24U ||
                                      (5U * hierarchyDiffCount > std::max<std::size_t>(hierarchyBuiltActiveCount, 1U));
        if (rebuildHierarchy) {
            hierarchyBuiltActiveSigns = activeSigns;
            hierarchyBuiltActiveCount = activeCount;
        }
        lastLinearIterations = sphericalMultigrid::solveScalarMultigridConjugateGradient(
            matrixView, grid.subdivisionLevel, rightHandSide, currentOffsets, iterationTolerance,
            maximumLinearSolverIterations, rebuildHierarchy, conjugateGradientWorkspace, workQueue);
        lastSolvedTolerance = iterationTolerance;
        if (activeSetConverged) {
            break;
        }
    }

    dispatchSpreadingChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                double spreadingVolume = 0.0;
                const std::int8_t sign = activeSigns[edgeIndex];
                if (sign != 0) {
                    const auto& edge = network.edges[edgeIndex];
                    const double directionSign = static_cast<double>(sign);
                    const double excessHeight =
                        directionSign * (currentOffsets[edge.firstColumn] - currentOffsets[edge.secondColumn]) -
                        edgeYieldHeights[edgeIndex];
                    if (excessHeight > 0.0) {
                        spreadingVolume = directionSign * edgeConductances[edgeIndex] * excessHeight;
                    }
                }
                plannedEdgeVolumesOut[edgeIndex] = basalVolumes[edgeIndex] + spreadingVolume;
            }
        });
    return {};
}

} // namespace derivean::simulation::crustalTectonics
