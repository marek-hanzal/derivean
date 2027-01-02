#pragma once

#include "column-fracture/schema/MembraneSolverWorkspace.hpp"
#include "column-fracture/schema/RigidPlateMultigridHierarchy.hpp"
#include "column-fracture/schema/RigidPlateMultigridWorkspace.hpp"
#include "column-fracture/schema/TangentVector2D.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFracture {

// Builds a strength-aware multi-level 3-DOF Euler-pole algebraic multigrid hierarchy (Vanek, Mandel & Brezina 1996;
// Adams 2002; Notay 2010; docs/credits.md) that preserves exact spherical Killing invariance across arbitrary fault
// networks without artificial plate-count caps. Strictly 1T == NT bitwise deterministic.
[[nodiscard]] bool buildRigidPlateMultigridHierarchy(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                     const MembraneSolverWorkspace& membraneWorkspace,
                                                     std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                                     std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                                     RigidPlateMultigridHierarchy& hierarchyInOut,
                                                     RigidPlateMultigridWorkspace& workspaceInOut,
                                                     core::WorkQueue* workQueue = nullptr);

// Refreshes all coarse Galerkin 3x3 blocks and the coarsest Cholesky factor in place using cached aggregation topology
// and fine-to-coarse slot maps (strictly 1T == NT bitwise deterministic).
[[nodiscard]] bool refreshRigidPlateMultigridValues(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                    const MembraneSolverWorkspace& membraneWorkspace,
                                                    std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                                    std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                                    RigidPlateMultigridHierarchy& hierarchyInOut,
                                                    RigidPlateMultigridWorkspace& workspaceInOut,
                                                    core::WorkQueue* workQueue = nullptr);

// Decides deterministically whether a fractured multi-plate mesh at or above minimumRigidPlateMultigridSubdivisionLevel
// (default L5+) warrants 3-DOF rigid-body algebraic multigrid and builds or refreshes the cached hierarchy in place
// without cross-run state leakage.
[[nodiscard]] bool tryPrepareRigidPlateMultigridPreconditioner(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> cellBasalStiffnessNewtonsPerMeter,
    std::span<const double> edgeSpringStiffnessNewtonsPerMeter, std::span<const double> edgeDamageForCoarsePlates,
    bool enableRigidPlateCoarsePreconditioner, bool rebuildPreconditioner, bool rebuildPreconditionerTopology,
    MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue = nullptr,
    std::uint32_t minimumRigidPlateMultigridSubdivisionLevel = 5U);

// Applies one symmetric fine-level damped block-Jacobi + coarse 3-DOF Euler-pole K-cycle (Notay & Vassilevski 2008)
// preconditioner sweep mapping fine 2D-tangent residual to preconditioned correction. Optionally fuses up to
// flexibleKrylovHistoryCapacity inner products (preconditioned . projectionAction_j) into the fine post-smooth pass to
// avoid extra queue barriers.
void applyRigidPlateMultigridPreconditioner(
    const MembraneSolverWorkspace& membraneWorkspace, const RigidPlateMultigridHierarchy& hierarchy,
    std::span<const TangentVector2D> residual, std::span<TangentVector2D> preconditionedOut,
    RigidPlateMultigridWorkspace& workspace, core::WorkQueue* workQueue = nullptr,
    std::span<const TangentVector2D* const> projectionActions = {}, std::span<double> chunkProjectionSumsOut = {},
    bool finePreSmoothAlreadyComputed = false);

} // namespace derivean::simulation::columnFracture
