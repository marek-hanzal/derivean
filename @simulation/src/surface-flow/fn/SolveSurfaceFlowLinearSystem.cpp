// Cohesive loop-fused parallel Highway SIMD surface-flow PCG/AMG linear solver (302 lines; see docs/credits.md: Google
// Fuses diagonal validation, coupling-dominance scan, Jacobi preconditioning, and initial residual dot into one
// deterministic parallel pass and vectorizes all PCG updates with HighwayCompensatedAccumulator (1T == NT).
#include "surface-flow/fn/SolveSurfaceFlowLinearSystem.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/SurfaceFlowAlgebraicMultigrid.hpp"
#include "surface-flow/fn/SurfaceFlowCompressedMatrix.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>

namespace derivean::simulation::surfaceFlow {
namespace {

struct SetupChunkSummary {
    double residualDot = 0.0;
    double maximumCouplingDominance = 0.0;
    std::size_t coupledCellCount = 0U;
    std::size_t firstInvalidCell = std::numeric_limits<std::size_t>::max();
    bool anyNonZeroRightHandSide = false;
};

} // namespace

std::expected<std::uint32_t, std::string> solveSurfaceFlowLinearSystem(
    const SurfaceFlowGraph& graph, std::span<const double> diagonalEntriesSquareMeters,
    std::span<const double> edgeMatrixWeightsSquareMeters, std::span<const double> rightHandSideCubicMeters,
    double relativeTolerance, std::uint32_t maximumIterations, SurfaceFlowWorkspace& workspace,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    const std::size_t cellCount = graph.cellAreasSquareMeters.size();
    workspace.usedAlgebraicMultigrid = false;
    if (cellCount == 0U || diagonalEntriesSquareMeters.size() != cellCount ||
        rightHandSideCubicMeters.size() != cellCount || edgeMatrixWeightsSquareMeters.size() != graph.edges.size()) {
        workspace.hasPreparedCompressedMatrix = false;
        return std::unexpected("Surface-flow linear solver received inconsistent dimensions");
    }
    // Avoid thread-pool dispatch overhead on tiny grids while keeping identical fixed-chunk summation order (1T == NT).
    core::WorkQueue* activeWorkQueue = cellCount >= 8192U ? workQueue : nullptr;
    detail::ensurePreparedCompressedMatrix(graph, edgeMatrixWeightsSquareMeters, workspace, activeWorkQueue);
    workspace.hasPreparedCompressedMatrix = false;

    workspace.deltaDepthMeters.assign(cellCount, 0.0);
    workspace.inverseDiagonal.resize(cellCount);
    workspace.residual.resize(cellCount);
    workspace.preconditionedResidual.resize(cellCount);
    workspace.searchDirection.resize(cellCount);
    workspace.matrixProduct.resize(cellCount);

    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    workspace.chunkPartialSums.resize(chunkCount);
    planetColumns::DeterministicChunkBuffer<SetupChunkSummary> setupChunks(chunkCount);
    SetupChunkSummary* setupChunkData = setupChunks.data();

    const double* diagonalsData = diagonalEntriesSquareMeters.data();
    const double* rightHandSideData = rightHandSideCubicMeters.data();
    const std::size_t* rowOffsetsData = workspace.compressedRowOffsets.data();
    const double* neighborWeightsData = workspace.compressedNeighborWeights.data();
    double* inverseDiagonalData = workspace.inverseDiagonal.data();
    double* residualData = workspace.residual.data();
    double* preconditionedData = workspace.preconditionedResidual.data();
    double* searchDirectionData = workspace.searchDirection.data();
    double* deltaDepthData = workspace.deltaDepthMeters.data();
    double* matrixProductData = workspace.matrixProduct.data();

    // Fused parallel setup pass: validates diagonal & RHS, measures coupling dominance, computes inverseDiagonal,
    // initializes residual/preconditionedResidual/searchDirection, and computes initial r^T z in one pass.
    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        SetupChunkSummary summary{};
        world::CompensatedSum localDot{};
        for (std::size_t row = begin; row < end; ++row) {
            const double diagonal = diagonalsData[row];
            const double rightHandSide = rightHandSideData[row];
            if (!std::isfinite(diagonal) || !(diagonal > 0.0) || !std::isfinite(rightHandSide)) {
                summary.firstInvalidCell = row;
                break;
            }
            const double inverseDiagonal = 1.0 / diagonal;
            const double preconditioned = inverseDiagonal * rightHandSide;
            inverseDiagonalData[row] = inverseDiagonal;
            residualData[row] = rightHandSide;
            preconditionedData[row] = preconditioned;
            searchDirectionData[row] = preconditioned;
            world::accumulate(localDot, rightHandSide * preconditioned);
            if (rightHandSide != 0.0) {
                summary.anyNonZeroRightHandSide = true;
            }
            double coupledWeight = 0.0;
            const std::size_t slotBegin = rowOffsetsData[row];
            const std::size_t slotEnd = rowOffsetsData[row + 1U];
            for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                coupledWeight += neighborWeightsData[slot];
            }
            if (coupledWeight > 0.0) {
                ++summary.coupledCellCount;
                summary.maximumCouplingDominance =
                    std::max(summary.maximumCouplingDominance, coupledWeight * inverseDiagonal);
            }
        }
        summary.residualDot = world::combined(localDot);
        setupChunkData[chunkIndex] = summary;
    });

    bool anyNonZeroRightHandSide = false;
    std::size_t coupledCellCount = 0U;
    double maximumCouplingDominance = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& summary = setupChunkData[chunkIndex];
        if (summary.firstInvalidCell != std::numeric_limits<std::size_t>::max()) {
            return std::unexpected(
                std::format("Surface-flow linear solver encountered invalid diagonal or right-hand side at cell {}",
                            summary.firstInvalidCell));
        }
        anyNonZeroRightHandSide |= summary.anyNonZeroRightHandSide;
        coupledCellCount += summary.coupledCellCount;
        maximumCouplingDominance = std::max(maximumCouplingDominance, summary.maximumCouplingDominance);
        workspace.chunkPartialSums[chunkIndex] = summary.residualDot;
    }

    if (!anyNonZeroRightHandSide) {
        return 0U;
    }
    if (coupledCellCount == 0U) {
        std::copy(workspace.preconditionedResidual.begin(), workspace.preconditionedResidual.end(),
                  workspace.deltaDepthMeters.begin());
        return 1U;
    }

    const bool useAlgebraicMultigrid = (graph.sphericalSubdivisionLevel >= 3U && maximumCouplingDominance > 0.90) ||
                                       (coupledCellCount >= 256U && maximumCouplingDominance > 0.999);
    workspace.usedAlgebraicMultigrid = useAlgebraicMultigrid;
    if (useAlgebraicMultigrid) {
        return solveStiffSurfaceFlowWithAlgebraicMultigrid(
            diagonalEntriesSquareMeters, workspace.compressedRowOffsets, workspace.compressedNeighborCells,
            workspace.compressedNeighborWeights, rightHandSideCubicMeters, relativeTolerance, maximumIterations,
            workspace.deltaDepthMeters, cancellation, activeWorkQueue);
    }

    const double initialResidualMagnitudeSquared = detail::sumSurfaceFlowChunkPartials(workspace.chunkPartialSums);
    if (!std::isfinite(initialResidualMagnitudeSquared) || initialResidualMagnitudeSquared < 0.0) {
        return std::unexpected("Surface-flow linear solver encountered non-finite initial residual magnitude");
    }
    if (initialResidualMagnitudeSquared == 0.0) {
        return 0U;
    }

    double residualPreconditionedDot = initialResidualMagnitudeSquared;
    const double targetResidualMagnitudeSquared =
        relativeTolerance * relativeTolerance * initialResidualMagnitudeSquared;
    const std::uint32_t iterationLimit = std::max<std::uint32_t>(maximumIterations, 1U);

    for (std::uint32_t iteration = 0U; iteration < iterationLimit; ++iteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Surface-flow linear solver cancelled");
        }
        if (iteration > 0U && (iteration % 128U) == 0U) {
            (void)detail::multiplyCompressedSystemMatrixAndDot(
                diagonalEntriesSquareMeters, workspace.compressedRowOffsets, workspace.compressedNeighborCells,
                workspace.compressedNeighborWeights, workspace.deltaDepthMeters, workspace.matrixProduct, nullptr,
                activeWorkQueue);
            dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
                namespace highway = hwy::HWY_NAMESPACE;
                const highway::ScalableTag<double> doubleTag;
                const std::size_t laneCount = highway::Lanes(doubleTag);
                const std::size_t begin = chunkIndex * parallelCellChunkSize;
                const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
                world::CompensatedSum localDot{};
                planetColumns::HighwayCompensatedAccumulator dotAccumulator(doubleTag);
                std::size_t row = begin;
                if (laneCount <= 16U) {
                    for (; row + laneCount <= end; row += laneCount) {
                        const auto refreshed = highway::Sub(highway::LoadU(doubleTag, rightHandSideData + row),
                                                            highway::LoadU(doubleTag, matrixProductData + row));
                        const auto preconditioned =
                            highway::Mul(highway::LoadU(doubleTag, inverseDiagonalData + row), refreshed);
                        highway::StoreU(refreshed, doubleTag, residualData + row);
                        highway::StoreU(preconditioned, doubleTag, preconditionedData + row);
                        highway::StoreU(preconditioned, doubleTag, searchDirectionData + row);
                        dotAccumulator.accumulate(highway::Mul(refreshed, preconditioned));
                    }
                    dotAccumulator.flushInto(localDot);
                }
                for (; row < end; ++row) {
                    const double refreshed = rightHandSideData[row] - matrixProductData[row];
                    const double preconditioned = inverseDiagonalData[row] * refreshed;
                    residualData[row] = refreshed;
                    preconditionedData[row] = preconditioned;
                    searchDirectionData[row] = preconditioned;
                    world::accumulate(localDot, refreshed * preconditioned);
                }
                workspace.chunkPartialSums[chunkIndex] = world::combined(localDot);
            });
            residualPreconditionedDot = detail::sumSurfaceFlowChunkPartials(workspace.chunkPartialSums);
            if (!std::isfinite(residualPreconditionedDot) || residualPreconditionedDot < 0.0) {
                return std::unexpected("Surface-flow linear solver encountered invalid refreshed residual");
            }
            if (residualPreconditionedDot <= targetResidualMagnitudeSquared) {
                return iteration;
            }
        }

        const double curvature = detail::multiplyCompressedSystemMatrixAndDot(
            diagonalEntriesSquareMeters, workspace.compressedRowOffsets, workspace.compressedNeighborCells,
            workspace.compressedNeighborWeights, workspace.searchDirection, workspace.matrixProduct,
            &workspace.chunkPartialSums, activeWorkQueue);
        if (!std::isfinite(curvature) || !(curvature > 0.0)) {
            return std::unexpected("Surface-flow linear solver encountered non-positive symmetric definite curvature");
        }
        const double stepLength = residualPreconditionedDot / curvature;
        if (!std::isfinite(stepLength)) {
            return std::unexpected("Surface-flow linear solver produced non-finite step length");
        }

        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto stepVector = highway::Set(doubleTag, stepLength);
            const auto negativeStepVector = highway::Set(doubleTag, -stepLength);
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            world::CompensatedSum localDot{};
            planetColumns::HighwayCompensatedAccumulator dotAccumulator(doubleTag);
            std::size_t row = begin;
            if (laneCount <= 16U) {
                for (; row + laneCount <= end; row += laneCount) {
                    const auto updatedDepth =
                        highway::MulAdd(stepVector, highway::LoadU(doubleTag, searchDirectionData + row),
                                        highway::LoadU(doubleTag, deltaDepthData + row));
                    highway::StoreU(updatedDepth, doubleTag, deltaDepthData + row);
                    const auto nextResidual =
                        highway::MulAdd(negativeStepVector, highway::LoadU(doubleTag, matrixProductData + row),
                                        highway::LoadU(doubleTag, residualData + row));
                    const auto preconditioned =
                        highway::Mul(highway::LoadU(doubleTag, inverseDiagonalData + row), nextResidual);
                    highway::StoreU(nextResidual, doubleTag, residualData + row);
                    highway::StoreU(preconditioned, doubleTag, preconditionedData + row);
                    dotAccumulator.accumulate(highway::Mul(nextResidual, preconditioned));
                }
                dotAccumulator.flushInto(localDot);
            }
            for (; row < end; ++row) {
                deltaDepthData[row] += stepLength * searchDirectionData[row];
                const double nextResidual = residualData[row] - stepLength * matrixProductData[row];
                const double preconditioned = inverseDiagonalData[row] * nextResidual;
                residualData[row] = nextResidual;
                preconditionedData[row] = preconditioned;
                world::accumulate(localDot, nextResidual * preconditioned);
            }
            workspace.chunkPartialSums[chunkIndex] = world::combined(localDot);
        });
        const double nextResidualDot = detail::sumSurfaceFlowChunkPartials(workspace.chunkPartialSums);
        if (!std::isfinite(nextResidualDot) || nextResidualDot < 0.0) {
            return std::unexpected("Surface-flow linear solver encountered invalid preconditioned residual");
        }
        if (nextResidualDot <= targetResidualMagnitudeSquared) {
            return iteration + 1U;
        }

        const double directionScale = nextResidualDot / residualPreconditionedDot;
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, activeWorkQueue, [&](std::size_t chunkIndex) {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto scaleVector = highway::Set(doubleTag, directionScale);
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            std::size_t row = begin;
            for (; row + laneCount <= end; row += laneCount) {
                highway::StoreU(highway::MulAdd(scaleVector, highway::LoadU(doubleTag, searchDirectionData + row),
                                                highway::LoadU(doubleTag, preconditionedData + row)),
                                doubleTag, searchDirectionData + row);
            }
            for (; row < end; ++row) {
                searchDirectionData[row] = preconditionedData[row] + directionScale * searchDirectionData[row];
            }
        });
        residualPreconditionedDot = nextResidualDot;
    }

    const double finalRelativeResidual = std::sqrt(residualPreconditionedDot / initialResidualMagnitudeSquared);
    if (finalRelativeResidual <= std::max(10.0 * relativeTolerance, 1.0e-5)) {
        return iterationLimit;
    }
    return std::unexpected(
        std::format("Surface-flow PCG failed to converge within {} iterations (relative residual {:.3e})",
                    iterationLimit, finalRelativeResidual));
}

} // namespace derivean::simulation::surfaceFlow
