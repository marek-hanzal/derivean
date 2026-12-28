#pragma once

#include "brittle-discontinuity/schema/ContinuumFoldField.hpp"
#include "brittle-discontinuity/schema/CrossCuttingIntrusionBody.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

// Combined 3D structural coordinate transformation x -> x - Delta_u(x), fold warp, intrusion body, and damage halo.
struct StructuralFieldEvaluation {
    glm::dvec3 totalMaterialDisplacementMeters{0.0, 0.0, 0.0};
    glm::dvec3 restoredMaterialOriginDirection{0.0, 1.0, 0.0};
    double restoredStratigraphicElevationMeters = 0.0;
    double verticalShearOffsetMeters = 0.0;
    double crushedZoneDamageAddition = 0.0;
    double effectiveBrittleDamageFraction = 0.0;
    ContinuumFoldField foldField{};
    CrossCuttingIntrusionBody intrusionBody{};
    double dominantDiscontinuityDipRadians = 0.0;
    glm::dvec3 dominantDiscontinuityNormalUnit{0.0, 0.0, 0.0};
    std::uint32_t contributingDiscontinuityCount = 0U;
};

} // namespace derivean::engine::brittleDiscontinuity
