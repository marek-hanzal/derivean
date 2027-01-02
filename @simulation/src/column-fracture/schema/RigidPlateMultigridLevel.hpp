#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {

using SymmetricBlock3x3Double = std::array<double, 9U>;

// Single 3-DOF Euler-pole coarse operator level in the algebraic rigid-body multigrid hierarchy
// (Vanek, Mandel & Brezina 1996; Adams 2002; Notay 2010; docs/credits.md).
struct RigidPlateMultigridLevel {
    std::uint32_t aggregateCount = 0U;
    std::vector<SymmetricBlock3x3Double> diagonalBlocks;
    std::vector<SymmetricBlock3x3Double> inverseDiagonalBlocks;
    std::vector<std::uint32_t> rowOffsets;
    std::vector<std::uint32_t> upperTriangleOffsets;
    std::vector<std::uint32_t> neighborAggregates;
    std::vector<SymmetricBlock3x3Double> offDiagonalBlocks;
    std::vector<std::uint32_t> parentAggregateByChild;
    std::vector<std::uint32_t> childOffsetsByParent;
    std::vector<std::uint32_t> childIndicesByParent;
    std::vector<std::uint32_t> fineOffDiagonalToCoarseSlot;
};

} // namespace derivean::simulation::columnFracture
