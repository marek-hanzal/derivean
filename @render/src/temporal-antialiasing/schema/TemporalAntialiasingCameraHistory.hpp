#pragma once

#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::render::temporalAntialiasing {

// Double-precision planetary camera and chart snapshot enabling exact sub-nanometer motion-vector reprojection
// across local tangent chart re-anchoring while cleanly resetting on teleports, planet switches, or viewport changes.
struct TemporalAntialiasingCameraSnapshot {
    bool valid = false;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t reliefBaseRevision = 0U;
    std::uint64_t landingGeneration = 0U;
    double planetRadiusMeters = 0.0;
    glm::dvec3 chartEastAxis{1.0, 0.0, 0.0};
    glm::dvec3 chartUpAxis{0.0, 1.0, 0.0};
    glm::dvec3 chartSouthAxis{0.0, 0.0, 1.0};
    glm::dvec3 eyeProjectedChartMeters{0.0, 0.0, 0.0};
    glm::dvec3 cameraLookUnit{0.0, 0.0, -1.0};
    glm::dvec3 cameraViewUpUnit{0.0, 1.0, 0.0};
    glm::dvec3 sunDirectionWorldUnit{0.0, 1.0, 0.0};
    float surfaceAtmosphericPressureScale = 0.0f;
    std::uint8_t flashlightModeCode = 0U;
    float verticalFieldOfViewRadians = 0.0f;
    float aspectRatio = 1.0f;
    float nearPlaneMeters = 0.06f;
    float farPlaneMeters = 2097152.0f;
    std::uint32_t targetWidthPixels = 0U;
    std::uint32_t targetHeightPixels = 0U;
    std::optional<SDL_Rect> viewport{};
};

// Prepared per-frame temporal antialiasing configuration computed prior to visibility and shading passes.
struct TemporalAntialiasingPreparedFrame {
    bool active = false;
    bool resetHistory = true;
    std::uint32_t haltonPhaseIndex = 0U;
    std::uint32_t accumulatedHistoryFrameCount = 0U;
    std::uint32_t writeHistorySlotIndex = 0U;
    std::uint32_t readHistorySlotIndex = 1U;
    glm::vec2 subPixelJitterPixels{0.0f, 0.0f};
    glm::vec2 subPixelJitterNormalizedDevice{0.0f, 0.0f};
    glm::mat4 previousUnjitteredViewProjectionInCurrentChart{1.0f};
    TemporalAntialiasingCameraSnapshot cameraSnapshot{};
};

} // namespace derivean::render::temporalAntialiasing
