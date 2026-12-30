#pragma once

#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::columnClimate {

// Active-cell-aware non-symmetric coarse Galerkin operator A_c = P_0^T A P_0 in compressed sparse row format:
//   (A_c * x)_I = diagonalWeights[I] * x_I + sum_{slot = rowOffsets[I]}^{rowOffsets[I + 1] - 1}
//                                              offDiagonalWeights[slot] * x_{neighborCellIndices[slot]}
// Inactive coarse aggregates (zero active fine children) carry activeCellMask[I] == 0 and diagonalWeights[I] == 1.0.
struct SparseVoronoiCoarseMatrixLevel {
    std::uint32_t cellCount = 0U;
    std::vector<double> diagonalWeights;
    std::vector<double> baseTransportDiagonalWeights;
    std::vector<double> inverseDiagonalWeights;
    std::vector<std::uint8_t> activeCellMask;
    std::vector<std::uint32_t> rowOffsets;
    std::vector<std::uint32_t> neighborCellIndices;
    std::vector<double> offDiagonalWeights;
};

// Dense partial-pivoting LU factorization for the coarsest spherical Voronoi level (L1, 42 cells).
struct DensePartialPivotFactorization {
    std::uint32_t dimension = 0U;
    std::vector<double> factoredEntries;
    std::vector<std::uint32_t> pivotIndices;
    bool valid = false;
};

// Reusable non-symmetric spherical geometric multigrid hierarchy and V-cycle scratch workspace for right-preconditioned
// BiCGSTAB over general Voronoi advection-diffusion and vorticity PDEs (Notay 2010; van der Vorst 1992; credits.md).
struct SparseVoronoiMultigridHierarchy {
    std::uint32_t finestSubdivisionLevel = 0U;
    std::shared_ptr<const sphericalMultigrid::SphericalGridHierarchy> geometryHierarchy;
    double coarseCorrectionOverrelaxation = 1.0;
    // Coarse levels indexed 0 .. (finestSubdivisionLevel - 2), where index 0 is coarsest L1 (42 cells).
    std::vector<SparseVoronoiCoarseMatrixLevel> coarseLevels;
    DensePartialPivotFactorization coarsestFactorization;
    std::vector<double> finestSmootherScratch;
    std::vector<double> coarseSmootherScratch;
    std::vector<std::vector<double>> coarseRightHandSides;
    std::vector<std::vector<double>> coarseSolutions;
    std::vector<std::vector<double>> coarseResiduals;
    std::vector<double> coarsestPermutedRightHandSide;
    std::vector<double> diagonalRefreshScratchPrimary;
    std::vector<double> diagonalRefreshScratchSecondary;
    bool topologyReady = false;
    bool hasBaseTransportDiagonal = false;
};

} // namespace derivean::simulation::columnClimate
