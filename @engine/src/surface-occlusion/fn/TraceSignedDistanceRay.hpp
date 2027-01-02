#pragma once

#include "surface-occlusion/constant/SurfaceOcclusionConstants.hpp"
#include "surface-occlusion/schema/SignedDistanceFieldQuery.hpp"
#include "surface-occlusion/schema/SignedDistanceRayHit.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceOcclusion {

// Evaluates the signed distance [m] and outward surface normal unit vector at a chart-space point using the bound
// analytical evaluator, live 3D LocalSignedDistanceCollisionField, or far-field SurfaceRelief heightfield.
[[nodiscard]] bool sampleSignedDistanceAndNormalChart(const SignedDistanceFieldQuery& query,
                                                      glm::dvec3 chartPointMeters, double& signedDistanceMetersOut,
                                                      glm::dvec3& normalChartUnitOut,
                                                      bool& insideLocalFieldOut) noexcept;

// Sphere-traces a ray in chart (east, elevation, south) coordinates up to maximumRangeMeters against the bound 3D
// signed-distance field with optional far-field relief or reference ground continuation.
[[nodiscard]] SignedDistanceRayHit traceSignedDistanceRay(
    const SignedDistanceFieldQuery& query, glm::dvec3 originChartMeters, glm::dvec3 directionChartUnit,
    double maximumRangeMeters, double startOffsetMeters = signedDistanceRayStartOffsetMeters,
    std::uint32_t maximumStepCount = signedDistanceMaximumSphereTraceSteps) noexcept;

} // namespace derivean::engine::surfaceOcclusion
