// Matrix-free 2D-tangent hybrid multigrid + rigid-plate PCG spherical membrane equilibrium solver: solves SPD
// central-force elastic/viscous membrane equilibrium directly in interleaved 2D (East, North) tangent coordinates for
// exact rigid-rotation invariance, branchless 6-slot L2-resident SpMV, additive spherical 2x2-block V-cycle multigrid
// + rigid-plate Euler-pole coarse deflation on L4+, block-Jacobi + coarse PCG on L1-L3, and bitwise 1T == NT parity.
#pragma once

#include "column-fracture/fn/RigidPlateCoarsePreconditioner.hpp"
#include "column-fracture/schema/ActiveTangentMembraneLink.hpp"
#include "column-fracture/schema/CompactCoarseTangentFrame.hpp"
#include "column-fracture/schema/CompactMembraneGeometry.hpp"
#include "column-fracture/schema/MembraneSolveReport.hpp"
#include "column-fracture/schema/MembraneSolverWorkspace.hpp"
#include "column-fracture/schema/StaticTangentMembraneLink.hpp"
#include "column-fracture/schema/SymmetricBlock2x2.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFracture {

// Thread-safe cache of immutable 2D-tangent stencils keyed on grid topology and planetary radius.
[[nodiscard]] std::shared_ptr<const CompactMembraneGeometry> acquireCompactMembraneGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid);

// Exact spherical parallel-transported normal opening across Voronoi edge e = (i, j) [m].
// Positive = extension/opening; identically zero under ANY rigid-body rotation omega x n on S^2.
[[nodiscard]] inline double computeEdgeNormalOpeningMeters(
    const world::voronoiSphere::VoronoiSphereEdge& edge, const core::Vector3Double& firstDisplacementMeters,
    const core::Vector3Double& secondDisplacementMeters) noexcept {
    const double firstTowardSecond = core::computeDotProduct(firstDisplacementMeters, edge.outwardTangentFromFirst);
    const double secondTowardFirst = core::computeDotProduct(secondDisplacementMeters, edge.outwardTangentFromSecond);
    return -(firstTowardSecond + secondTowardFirst);
}

// Matrix-free 2x2 tangent-block hybrid multigrid + rigid-plate PCG solver for spherical lithospheric elasticity and
// thin-viscous-sheet plate balance. Executes purely in interleaved local 2D (East, North) tangent coordinates for cache
// locality, single-load neighbor gathers, and bitwise 1T == NT determinism.
[[nodiscard]] MembraneSolveReport solveMatrixFreeMembraneEquilibrium(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellBasalStiffnessNewtonsPerMeter,
    std::span<const double> edgeSpringStiffnessNewtonsPerMeter, MembraneSolverWorkspace& workspace,
    std::uint32_t maximumIterations, double relativeTolerance, core::WorkQueue* workQueue = nullptr,
    std::span<const double> edgeDamageForCoarsePlates = {}, bool enableRigidPlateCoarsePreconditioner = true,
    bool rebuildPreconditioner = true, bool rebuildPreconditionerTopology = true,
    std::uint32_t minimumRigidPlateMultigridSubdivisionLevel = 5U);

} // namespace derivean::simulation::columnFracture
