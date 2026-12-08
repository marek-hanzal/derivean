#pragma once

#include "shadow/type/ShadowCascadeDrawPlan.hpp"
#include "shadow/type/ShadowFragmentUniforms.hpp"
#include "shadow/type/ShadowVertexUniforms.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Builds texel-snapped 4-cascade ortho light matrices and domain sub-grid draw plans for the
// nested 512x512 GPU surface domains (D0..D3), eliminating shadow swimming across camera movement
// and surface anchor shifts while covering 0.125 m voxels through 14.5 km mountain ranges.
[[nodiscard]] ShadowCascadeDrawPlan buildShadowCascadeDrawPlan(
    const glm::vec3& cameraPositionMeters,
    const glm::vec3& sunDirectionEnu,
    double grainOriginEastMeters,
    double grainOriginNorthMeters,
    const glm::vec4& domainRemainderEastMeters,
    const glm::vec4& domainRemainderNorthMeters,
    float planetRadiusMeters,
    float planetReferenceFluidDepthMeters,
    std::uint32_t horizonSeamTriangleCount
) noexcept;

} // namespace derivean::render::world
