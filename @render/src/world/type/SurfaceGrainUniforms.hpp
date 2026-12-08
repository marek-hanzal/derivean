#pragma once

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) SurfaceGrainUniforms {
    glm::vec4 voxelLattice{0.0f}; // xy = anchor phase in voxel cells (east, minus north), z = voxels per meter, w = lattice mask
    std::array<glm::vec4, 3> octaveTransforms{}; // xy = wrapped noise phase, zw = cosine and sine of the octave rotation
    glm::vec4 octaveFrequencies{0.0f}; // xyz = noise cells per meter
};
static_assert(sizeof(SurfaceGrainUniforms) == 80U);

} // namespace derivean::render::world
