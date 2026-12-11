#pragma once

#include "camera/schema/CameraState.hpp"
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-session/schema/PlanetSessionStage.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::application {

struct SurfaceNavigation {
    engine::camera::CameraState camera;
    engine::camera::OrbitalDiagnosticOverlayMode mapMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    PlanetSessionStage sessionStage = PlanetSessionStage::WorldMap;
    std::optional<glm::vec2> pressedAt;
    std::optional<glm::vec2> lastClickPositionPixels;
    std::uint64_t lastClickTimestampNanoseconds = 0U;
    std::optional<glm::dvec3> pickedSurfaceDirection;
    bool opened = false;
    bool dragged = false;
    bool showRegionGrid = true;
    bool landingConfirmedByAction = false;
};

} // namespace derivean::application
