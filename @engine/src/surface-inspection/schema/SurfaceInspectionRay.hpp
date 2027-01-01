#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceInspection {

// Planet-centered world-frame ray [m] with a unit direction.
struct SurfaceInspectionRay {
    glm::dvec3 originWorldMeters{0.0, 0.0, 0.0};
    glm::dvec3 directionWorldUnit{0.0, -1.0, 0.0};

    [[nodiscard]] bool operator==(const SurfaceInspectionRay&) const = default;
};

} // namespace derivean::engine::surfaceInspection
