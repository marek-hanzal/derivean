#pragma once

#include "column-flexure/schema/SphericalFlexureWorkspace.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/BuildScalarMultigrid.hpp"
#include "spherical-multigrid/schema/CompactScalarLaplacianGeometry.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnFlexure::detail {

// Prepares or reuses a strictly SPD variable-coefficient screened-Helmholtz preconditioner
//   H = diag(sqrt(f_i)) + L_tilde, where L_tilde_ij = -0.5 * (sqrt(c_i) + sqrt(c_j)) * g_ij
// so two symmetric V-cycles M^{-1} = B_mg^2 approximate (L diag(c) L + diag(f))^{-1} with spectral condition number
// bounded near ~2 across all mesh resolutions L3..L7. Returns true when multigrid preconditioning is active.
[[nodiscard]] inline bool prepareFlexureMultigridPreconditioner(
    const world::voronoiSphere::VoronoiSphereGrid& grid,
    const sphericalMultigrid::CompactScalarLaplacianGeometry& laplacianGeometry, std::size_t chunkSize,
    SphericalFlexureWorkspace& workspace, core::WorkQueue* solverWorkQueue,
    sphericalMultigrid::ScalarMatrixView& helmholtzViewOut) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (grid.subdivisionLevel < 3U || cellCount < 162U) {
        return false;
    }

    const auto* cells = laplacianGeometry.cells.data();
    const double* bendingWeight = workspace.bendingWeightNewtonsPerMeter.data();
    const double* foundation = workspace.foundationStiffnessNewtonsPerMeter.data();
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumRatio(chunkCount, 0.0);
    double* maximumRatioPointer = chunkMaximumRatio.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, solverWorkQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRatio = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double diagonalSum = cells[cellIndex].geometricDiagonalSum;
                const double bendingDiagonal = bendingWeight[cellIndex] * diagonalSum * diagonalSum;
                const double ratio = bendingDiagonal / std::max(foundation[cellIndex], 1.0e-30);
                if (ratio > localMaximumRatio) {
                    localMaximumRatio = ratio;
                }
            }
            maximumRatioPointer[chunkIndex] = localMaximumRatio;
        });
    double maximumBendingToFoundationRatio = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        maximumBendingToFoundationRatio = std::max(maximumBendingToFoundationRatio, maximumRatioPointer[chunkIndex]);
    }
    // When foundation stiffness dominates bending everywhere, diagonal Jacobi-PCG already converges in 2-6 iterations.
    if (!(maximumBendingToFoundationRatio > 1.5)) {
        return false;
    }

    const std::size_t csrEdgeCount = laplacianGeometry.csrNeighborConductances.size();
    const bool metadataMatches =
        (workspace.cachedGridPointer == &grid) && (workspace.cachedCellCount == cellCount) &&
        workspace.helmholtzHierarchy.has_value() && workspace.helmholtzSquareRootFoundation.size() == cellCount &&
        workspace.helmholtzSquareRootBending.size() == cellCount && workspace.helmholtzDiagonal.size() == cellCount &&
        workspace.helmholtzConductances.size() == csrEdgeCount;
    bool canReuseHierarchy = false;
    if (metadataMatches) {
        planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkMatches(chunkCount, 1U);
        std::uint8_t* matchPointer = chunkMatches.data();
        const double* cachedSquareRootFoundation = workspace.helmholtzSquareRootFoundation.data();
        const double* cachedSquareRootBending = workspace.helmholtzSquareRootBending.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double squareRootFoundation = std::sqrt(foundation[cellIndex]);
                    const double squareRootBending = std::sqrt(bendingWeight[cellIndex]);
                    if (std::abs(squareRootFoundation - cachedSquareRootFoundation[cellIndex]) >
                            0.10 * std::max(cachedSquareRootFoundation[cellIndex], 1.0e-30) ||
                        std::abs(squareRootBending - cachedSquareRootBending[cellIndex]) >
                            0.10 * std::max({cachedSquareRootBending[cellIndex], squareRootBending, 1.0e-30})) {
                        matchPointer[chunkIndex] = 0U;
                        return;
                    }
                }
            });
        canReuseHierarchy = true;
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            if (matchPointer[chunkIndex] == 0U) {
                canReuseHierarchy = false;
                break;
            }
        }
    }

    if (!canReuseHierarchy) {
        workspace.helmholtzSquareRootFoundation.resize(cellCount);
        workspace.helmholtzSquareRootBending.resize(cellCount);
        workspace.helmholtzDiagonal.resize(cellCount);
        workspace.helmholtzConductances.resize(csrEdgeCount);
        double* squareRootFoundationPointer = workspace.helmholtzSquareRootFoundation.data();
        double* squareRootBendingPointer = workspace.helmholtzSquareRootBending.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    squareRootFoundationPointer[cellIndex] = std::sqrt(foundation[cellIndex]);
                    squareRootBendingPointer[cellIndex] = std::sqrt(bendingWeight[cellIndex]);
                }
            });

        const std::size_t* rowOffsets = laplacianGeometry.csrRowOffsets.data();
        const std::uint32_t* neighborCells = laplacianGeometry.csrNeighborCells.data();
        const double* geometricConductances = laplacianGeometry.csrNeighborConductances.data();
        double* diagonalPointer = workspace.helmholtzDiagonal.data();
        double* conductancePointer = workspace.helmholtzConductances.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, solverWorkQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double selfBeta = squareRootBendingPointer[cellIndex];
                    double offDiagonalSum = 0.0;
                    const std::size_t slotBegin = rowOffsets[cellIndex];
                    const std::size_t slotEnd = rowOffsets[cellIndex + 1U];
                    for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                        const double edgeConductance = 0.5 *
                                                       (selfBeta + squareRootBendingPointer[neighborCells[slot]]) *
                                                       geometricConductances[slot];
                        conductancePointer[slot] = edgeConductance;
                        offDiagonalSum += edgeConductance;
                    }
                    diagonalPointer[cellIndex] = squareRootFoundationPointer[cellIndex] + offDiagonalSum;
                }
            });

        helmholtzViewOut = sphericalMultigrid::ScalarMatrixView{
            .cellCount = cellCount,
            .columnCount = cellCount,
            .conductanceScale = 1.0,
            .diagonalEntries = workspace.helmholtzDiagonal,
            .rowOffsets = laplacianGeometry.csrRowOffsets,
            .neighborCells = laplacianGeometry.csrNeighborCells,
            .neighborConductances = workspace.helmholtzConductances,
        };
        auto builtHierarchy = sphericalMultigrid::buildScalarMultigridHierarchy(helmholtzViewOut, grid.subdivisionLevel,
                                                                                1U, solverWorkQueue);
        if (!builtHierarchy) {
            workspace.helmholtzHierarchy.reset();
            workspace.cachedGridPointer = nullptr;
            return false;
        }
        workspace.helmholtzHierarchy = std::move(*builtHierarchy);
        workspace.cachedGridPointer = &grid;
        workspace.cachedCellCount = cellCount;
    } else {
        helmholtzViewOut = sphericalMultigrid::ScalarMatrixView{
            .cellCount = cellCount,
            .columnCount = cellCount,
            .conductanceScale = 1.0,
            .diagonalEntries = workspace.helmholtzDiagonal,
            .rowOffsets = laplacianGeometry.csrRowOffsets,
            .neighborCells = laplacianGeometry.csrNeighborCells,
            .neighborConductances = workspace.helmholtzConductances,
        };
    }
    workspace.helmholtzIntermediate.resize(cellCount, 0.0);
    return true;
}

} // namespace derivean::simulation::columnFlexure::detail
