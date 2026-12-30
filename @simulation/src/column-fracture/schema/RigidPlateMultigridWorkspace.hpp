#pragma once

#include "column-fracture/schema/RigidPlateBoundaryEdge.hpp"
#include "column-fracture/schema/RigidPlateMultigridLevel.hpp"
#include "column-fracture/schema/TangentVector2D.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {

struct FirstLevelGalerkinEntry {
    std::uint32_t neighborAggregate = 0U;
    SymmetricBlock3x3Double block{};
};

struct FirstLevelAssemblyChunkBuffer {
    std::vector<FirstLevelGalerkinEntry> entries;
    std::vector<RigidPlateBoundaryEdge> boundaryEdges;
    std::vector<FirstLevelGalerkinEntry> localRow;
    std::vector<RigidPlateBoundaryEdge> localBoundaries;
};

// Preallocated zero-allocation scratch storage for 3-DOF rigid-body algebraic multigrid K-cycles, rebuilds, and
// FPCG(6).
struct RigidPlateMultigridWorkspace {
    static constexpr std::size_t flexibleKrylovHistoryCapacity = 6U;
    static constexpr std::size_t flexibleKrylovRingCapacity = flexibleKrylovHistoryCapacity + 1U;

    std::vector<TangentVector2D> fineSmoothedSolution;
    std::vector<std::vector<double>> levelRightHandSides;
    std::vector<std::vector<double>> levelSolutions;
    std::vector<std::vector<double>> levelSmootherScratch;
    std::vector<std::vector<double>> levelKrylovPrimaryDirection;
    std::vector<std::vector<double>> levelKrylovPrimaryAction;
    std::vector<std::vector<double>> levelKrylovResidual;
    std::vector<std::vector<double>> levelKrylovSecondaryDirection;
    std::vector<std::vector<double>> levelKrylovSecondaryAction;
    std::vector<double> buildCellMaximumStiffness;
    std::vector<FirstLevelAssemblyChunkBuffer> buildFirstLevelChunkBuffers;
    std::vector<std::uint32_t> buildFirstLevelRowCounts;
    std::vector<std::uint32_t> buildFirstLevelBoundaryCounts;
    std::vector<std::uint32_t> buildChildWriteCursors;
    std::vector<std::uint8_t> buildAggregateSizes;
    std::vector<std::uint32_t> buildRemappedIdentifiers;
    std::vector<double> buildCoarseMaximumCouplingSquared;
    std::vector<double> buildCoarseEdgeCouplingSquared;
    std::vector<std::uint32_t> buildParentByAggregateScratch;
    std::vector<double> coarsestLowerTriangleScratch;
    std::array<std::vector<TangentVector2D>, flexibleKrylovRingCapacity> flexibleDirections;
    std::array<std::vector<TangentVector2D>, flexibleKrylovRingCapacity> flexibleActions;
    std::array<double, flexibleKrylovRingCapacity> flexibleCurvatures{};
    std::vector<double> chunkProjectionScratch;
};

} // namespace derivean::simulation::columnFracture
