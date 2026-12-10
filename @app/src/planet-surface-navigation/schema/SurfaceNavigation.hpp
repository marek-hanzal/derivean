#pragma once

#include "camera/type/CameraState.hpp"
#include "camera/type/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-session/schema/PlanetSessionStage.hpp"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::application {

struct SurfaceNavigation {
    engine::camera::CameraState camera;
    engine::camera::OrbitalDiagnosticOverlayMode mapMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    PlanetSessionStage sessionStage = PlanetSessionStage::WorldMap;
    std::optional<glm::vec2> pressedAt;
    std::optional<glm::dvec3> pickedSurfaceDirection;
    bool opened = false;
    bool dragged = false;
    bool showRegionGrid = true;
    bool landingConfirmedByKeyboard = false;
};

} // namespace derivean::application
