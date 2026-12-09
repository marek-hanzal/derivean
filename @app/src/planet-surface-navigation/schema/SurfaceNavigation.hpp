#pragma once

#include "camera/type/CameraState.hpp"
#include <glm/vec2.hpp>
#include <optional>

namespace derivean::application {

struct SurfaceNavigation {
    engine::camera::CameraState camera;
    std::optional<glm::vec2> pressedAt;
    bool opened = false;
    bool dragged = false;
};

} // namespace derivean::application
