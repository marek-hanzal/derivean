#pragma once

#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::temporalSuperResolution {

// Snapshot of the last committed frame's camera, viewport, lighting, and relief identity for continuity checks.
struct CommittedTemporalHistoryState {
    bool valid = false;
    TemporalResolutionMode mode = TemporalResolutionMode::Native;
    world::SurfaceFlashlightMode flashlightMode = world::SurfaceFlashlightMode::Off;
    bool clayGeometryMode = false;
    SDL_Rect displayViewport{0, 0, 0, 0};
    std::uint32_t internalWidthPixels = 0U;
    std::uint32_t internalHeightPixels = 0U;
    float renderScale = 1.0f;
    float aspectRatio = 1.6f;
    glm::mat4 unjitteredViewProjection{1.0f};
    glm::vec3 eyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 cameraLookUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 cameraRightUnit{1.0f, 0.0f, 0.0f};
    glm::vec3 sunDirectionWorldUnit{0.0f, 1.0f, 0.0f};
    world::SurfaceFrameIdentity surfaceFrameIdentity{};
};

} // namespace derivean::render::temporalSuperResolution
