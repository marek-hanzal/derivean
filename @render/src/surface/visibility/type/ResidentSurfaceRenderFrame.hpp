#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct ResidentSurfaceRenderFrame {
    bool hasPendingSurfaceShift;
    double pendingSurfaceShiftEastMeters;
    double pendingSurfaceShiftNorthMeters;
    glm::vec3 residentSurfaceCameraPositionMeters;
    glm::mat4 residentSurfaceViewProjectionMatrix;
    double residentGrainOriginEastMeters;
    double residentGrainOriginNorthMeters;
};

} // namespace derivean::render::world
