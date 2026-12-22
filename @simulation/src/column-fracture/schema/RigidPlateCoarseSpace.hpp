#pragma once

#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {

// Algebraic rigid-plate 3-DOF Euler-pole coarse subspace state and reusable build scratch buffers for two-level PCG
// (Nicolaides 1987; Vanek, Mandel & Brezina 1996; Stadler et al. 2010).
struct RigidPlateCoarseSpace {
    static constexpr std::uint32_t maximumCoarsePlateCount = 96U;
    static constexpr std::uint32_t minimumCellsPerCoarsePlate = 6U;

    bool isValid = false;
    std::uint32_t plateCount = 0U;
    std::vector<std::int32_t> cellPlateIndices;             // -1 for unaggregated sliver cells, else [0, plateCount)
    sphericalMultigrid::DenseCholeskyFactor choleskyFactor; // Packed lower-triangular L for A_c = Z^T A Z
    std::vector<double> chunkPlateTorqueBuffer;      // chunkCount * (3 * plateCount) deterministic reduction buffer
    std::vector<double> coarseRightHandSide;         // size = 3 * plateCount
    std::vector<double> coarseReductionCompensation; // size = 3 * plateCount (Neumaier error term for stride-1 sum)
    std::vector<double> coarseEulerVector;           // size = 3 * plateCount (R * omega_p in m/s)

    // Reusable build scratch buffers (overwritten completely on every buildRigidPlateCoarseSpace call).
    std::vector<double> scratchCellMaximumSpring;
    std::vector<std::uint8_t> scratchEdgeIsStrong;
    std::vector<std::int32_t> scratchRawComponent;
    std::vector<std::uint32_t> scratchBreadthFirstQueue;
    std::vector<std::uint32_t> scratchComponentSizes;
    std::vector<std::int32_t> scratchRawToSelectedPlate;
    std::vector<std::vector<std::uint32_t>> scratchComponentCellLists;
    std::vector<std::uint32_t> scratchQualifyingComponents;
    std::vector<double> scratchChunkBasalBlocks;
    std::vector<double> scratchChunkGalerkinMatrices;
    std::vector<double> scratchGalerkinMatrix;
    std::vector<double> scratchPackedLowerTriangle;

    void reset() noexcept {
        isValid = false;
        plateCount = 0U;
        choleskyFactor.dimension = 0U;
    }
};

} // namespace derivean::simulation::columnFracture
