#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::visibilityBuffer {

// Committed and staged unjittered previous-frame camera state enabling DRS- and Native-mode VRS motion vectors.
struct VisibilityPreviousCameraHistory {
    glm::mat4 previousUnjitteredViewProjection{1.0f};
    glm::vec3 previousEyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 previousCameraLookUnit{0.0f, 0.0f, -1.0f};
    world::SurfaceFrameIdentity previousFrameIdentity{};
    bool hasValidPreviousFrame = false;

    glm::mat4 pendingUnjitteredViewProjection{1.0f};
    glm::vec3 pendingEyeProjectedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 pendingCameraLookUnit{0.0f, 0.0f, -1.0f};
    world::SurfaceFrameIdentity pendingFrameIdentity{};
    bool hasPendingCommit = false;
};

} // namespace derivean::render::visibilityBuffer
