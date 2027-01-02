#pragma once

#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceOcclusion {

using SignedDistanceEvaluatorCallback = double (*)(const void* context, glm::dvec3 chartPointMeters) noexcept;

// Non-owning signed-distance query binding the live 3D local signed-distance field, optional far-field surface relief,
// or an exact analytical signed-distance evaluator for deterministic verification.
struct SignedDistanceFieldQuery {
    const surfaceExplorer::LocalSignedDistanceCollisionField* localSignedDistanceField = nullptr;
    const surfaceExplorer::SurfaceRelief* surfaceRelief = nullptr;
    glm::dvec3 chartEast{1.0, 0.0, 0.0};
    glm::dvec3 chartUp{0.0, 1.0, 0.0};
    glm::dvec3 chartSouth{0.0, 0.0, 1.0};
    double planetRadiusMeters = 6'371'000.0;
    double referenceGroundElevationMeters = 0.0;
    bool hasReferenceGroundPlane = false;
    bool allowFarFieldReliefContinuation = true;
    SignedDistanceEvaluatorCallback customSignedDistanceEvaluator = nullptr;
    const void* customContext = nullptr;
};

} // namespace derivean::engine::surfaceOcclusion
