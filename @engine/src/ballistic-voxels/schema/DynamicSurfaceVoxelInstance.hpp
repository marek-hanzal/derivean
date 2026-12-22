#pragma once

#include <cstdint>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::ballisticVoxels {

// Authoritative 3D physical voxel instance (incoming bolide cluster voxel or flying ballistic ejecta/rockfall voxel)
// rendered directly into the 3D planetary surface depth buffer and HDR radiance target.
struct DynamicSurfaceVoxelInstance {
    // Planet-centered 3D Cartesian position [m] in double precision for sub-millimeter precision on 6,371 km worlds.
    glm::dvec3 worldPositionMeters{0.0, 0.0, 0.0};
    // Unit quaternion rotating local cube axes into planet-centered world space.
    glm::quat worldOrientation{1.0f, 0.0f, 0.0f, 0.0f};
    float voxelEdgeMeters = 0.25f;
    glm::vec3 matteAlbedoRgb{0.14f, 0.13f, 0.12f};
    float temperatureKelvin = 290.0f;
    std::uint32_t materialSeed = 0U;
};

} // namespace derivean::engine::ballisticVoxels
