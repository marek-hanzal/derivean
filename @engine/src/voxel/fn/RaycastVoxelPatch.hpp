#pragma once

#include "fluid/type/NestedFluidCascade.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/VoxelColumnSample.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::voxel {

// Adaptive-step raymarch intersecting the continuous spherical planet surface and all 12
// live fluid cascade rings from 0.05 m out to the 262 km horizon.
VoxelColumnSample raycastPlanetSurfaceWithCascade(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const SurfaceAnchor& surfaceAnchor,
    const fluid::NestedFluidCascade& fluidCascade,
    const glm::vec3& rayOriginMeters,
    const glm::vec3& rayDirectionUnit,
    float maximumDistanceMeters
) noexcept;

} // namespace derivean::engine::voxel
