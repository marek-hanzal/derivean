#pragma once

#include "camera/type/CameraState.hpp"
#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include <glm/vec2.hpp>
#include <optional>

namespace derivean::application {

struct SurfaceNavigation {
    engine::camera::CameraState camera;
    engine::camera::OrbitalDiagnosticOverlayMode mapMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    std::optional<glm::vec2> pressedAt;
    bool opened = false;
    bool dragged = false;
    bool showRegionGrid = true;
};

} // namespace derivean::application
