#pragma once

#include "column-fracture/schema/ActiveTangentMembraneLink.hpp"
#include "column-fracture/schema/CompactMembraneGeometry.hpp"
#include "column-fracture/schema/RigidPlateCoarseSpace.hpp"
#include "column-fracture/schema/RigidPlateMultigridHierarchy.hpp"
#include "column-fracture/schema/RigidPlateMultigridWorkspace.hpp"
#include "column-fracture/schema/SymmetricBlock2x2.hpp"
#include "column-fracture/schema/TangentVector2D.hpp"
#include "spherical-multigrid/schema/TangentBlockMultigridOperator.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <memory>
#include <vector>

namespace derivean::simulation::columnFracture {

// Persistent matrix-free 2D-tangent hybrid multigrid + rigid-plate PCG workspace reused across linear solves.
struct MembraneSolverWorkspace {
    std::shared_ptr<const CompactMembraneGeometry> geometry;
    std::vector<core::Vector3Double> displacementMeters;
    std::vector<core::Vector3Double> rightHandSideNewtons;
    std::vector<TangentVector2D> solution;
    std::vector<TangentVector2D> residual;
    std::vector<TangentVector2D> preconditioned;
    std::vector<TangentVector2D> search;
    std::vector<TangentVector2D> action;
    std::vector<SymmetricBlock2x2> diagonalBlocks;
    std::vector<SymmetricBlock2x2> inverseBlocks;
    std::vector<ActiveTangentMembraneLink> activeLinks; // size = cellCount * 6
    std::vector<double> chunkResidualSums;
    std::vector<double> chunkRhoSums;
    std::vector<double> chunkMaximumAbsoluteResidual;
    RigidPlateCoarseSpace coarseSpace;
    std::vector<sphericalMultigrid::Block2x2> multigridDiagonalBlocks;
    std::vector<sphericalMultigrid::Block2x2> multigridOffDiagonalBlocks;
    sphericalMultigrid::TangentBlockMultigridHierarchy multigridHierarchy;
    sphericalMultigrid::TangentBlockMultigridBuildScratch multigridBuildScratch;
    sphericalMultigrid::TangentBlockMultigridWorkspace multigridWorkspace;
    std::vector<double> multigridChunkRhoSums;
    bool hasValidMultigridHierarchy = false;
    RigidPlateMultigridHierarchy rigidPlateMultigridHierarchy;
    RigidPlateMultigridWorkspace rigidPlateMultigridWorkspace;
    bool useRigidPlateMultigrid = false;

    void ensureGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid);
    void initializeGeometry(const world::voronoiSphere::VoronoiSphereGrid& grid);
};

} // namespace derivean::simulation::columnFracture
