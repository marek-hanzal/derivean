#pragma once

#include "surface-occlusion/schema/SignedDistanceFieldQuery.hpp"
#include "surface-occlusion/schema/SurfaceOcclusionProbeResult.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceOcclusion {

// Evaluates the lightweight 3D signed-distance probe around an observer position:
// 1. Two upwind rays against the prevailing wind vector compute continuous physical wind sheltering (wind shadow).
// 2. Six spatial rays (left, right, forward, backward, straight up, and elevated sky) quantify overhead dry shelter,
//    sky openness, and enclosure scale for precipitation masking and smooth acoustic environment transitions (#708).
[[nodiscard]] SurfaceOcclusionProbeResult evaluateSurfaceOcclusionProbe(
    const SignedDistanceFieldQuery& query, glm::dvec3 observerPositionChartMeters, glm::dvec3 observerForwardChartUnit,
    glm::dvec3 prevailingWindChartMetersPerSecond) noexcept;

} // namespace derivean::engine::surfaceOcclusion
