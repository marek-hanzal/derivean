#pragma once

#include "spherical-multigrid/schema/SinkhornDualWorkspace.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {

[[nodiscard]] SphericalHierarchyTransfer buildSphericalHierarchyLevelTransfer(
    const world::voronoiSphere::VoronoiSphereGrid& coarseGrid, const world::voronoiSphere::VoronoiSphereGrid& fineGrid);

void populateMantleToSurfaceBarycentricSupport(const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
                                               const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                               MantleToSurfaceGridMapping& mapping);

void subtractVectorMean(std::vector<double>& values) noexcept;

[[nodiscard]] double computeCompensatedInnerProduct(const std::vector<double>& first,
                                                    const std::vector<double>& second) noexcept;

void evaluateSinkhornDualState(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                               const MantleToSurfaceGridMapping& mapping, const std::vector<double>& potentials,
                               SinkhornDualWorkspace& workspace, double& dualObjectiveOutput,
                               double& maximumRelativeColumnErrorOutput, bool storeNormalizedWeights) noexcept;

void solveSinkhornNewtonDirection(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                  const MantleToSurfaceGridMapping& mapping, double maximumRelativeColumnError,
                                  SinkhornDualWorkspace& workspace) noexcept;

void solveSinkhornAreaPreservingWeights(const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
                                        const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                        MantleToSurfaceGridMapping& mapping);

} // namespace derivean::simulation::sphericalMultigrid::detail
