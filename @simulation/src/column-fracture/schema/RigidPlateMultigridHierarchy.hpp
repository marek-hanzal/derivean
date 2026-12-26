#pragma once

#include "column-fracture/schema/RigidPlateBoundaryEdge.hpp"
#include "column-fracture/schema/RigidPlateMultigridLevel.hpp"
#include "spherical-multigrid/fn/DenseCholeskySolver.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {

// Multi-level 3-DOF rigid-body algebraic aggregation hierarchy for high-contrast fractured spherical membranes.
// Level 0 is the fine 2D-tangent operator; coarseLevels[0..K-1] carry exact Killing-invariant 3-DOF Euler-pole blocks.
struct RigidPlateMultigridHierarchy {
    std::uint32_t fineCellCount = 0U;
    std::vector<std::uint32_t> fineCellToFirstLevelAggregate;
    std::vector<std::uint32_t> firstLevelChildOffsets;
    std::vector<std::uint32_t> firstLevelChildCells;
    std::vector<std::uint32_t> firstLevelBoundaryEdgeOffsets;
    std::vector<RigidPlateBoundaryEdge> firstLevelBoundaryEdges;
    std::vector<RigidPlateMultigridLevel> coarseLevels;
    sphericalMultigrid::DenseCholeskyFactor coarsestCholesky;
    bool hasZeroStiffnessBoundaryEdge = false;
    bool hasCoarsestCholesky = false;
    bool isValid = false;

    void reset() noexcept {
        fineCellCount = 0U;
        coarseLevels.clear();
        firstLevelBoundaryEdgeOffsets.clear();
        firstLevelBoundaryEdges.clear();
        hasZeroStiffnessBoundaryEdge = false;
        hasCoarsestCholesky = false;
        isValid = false;
    }
};

} // namespace derivean::simulation::columnFracture
