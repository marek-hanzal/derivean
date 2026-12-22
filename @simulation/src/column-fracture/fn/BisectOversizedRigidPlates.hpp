#pragma once

#include "column-fracture/schema/RigidPlateCoarseSpace.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::simulation::columnFracture {

// Recursively bisects oversized connected plates along their principal spatial axis into <= effectivePlateCap balanced
// rigid-body aggregates (Vanek, Mandel & Brezina 1996) and populates coarseSpace.cellPlateIndices.
[[nodiscard]] std::uint32_t bisectAndSelectRigidPlates(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                       RigidPlateCoarseSpace& coarseSpace,
                                                       std::uint32_t effectivePlateCap, bool skipWhenSinglePlate);

} // namespace derivean::simulation::columnFracture
