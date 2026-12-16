#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Per-renderer temporal eye-adaptation state tracked in base-2 logarithmic exposure space
// (Lagarde & de Rousiers 2014, section 5.1; Pattanaik et al. 2000).
struct CameraExposureAdaptationState {
    bool initialized = false;
    double adaptedLogarithmicExposure = 0.0;
    std::uint64_t lastSourceRunIdentity = 0U;
    std::uint64_t lastSourceMatterRevision = 0U;
    glm::dvec3 lastObserverWorldPositionMeters{0.0, 0.0, 0.0};
    bool lastDaylightEnabled = true;
};

} // namespace derivean::render::world
