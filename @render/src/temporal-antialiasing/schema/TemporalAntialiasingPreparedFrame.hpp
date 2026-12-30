#pragma once

#include "temporal-antialiasing/schema/TemporalAntialiasingCameraHistory.hpp"

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>

namespace derivean::render::temporalAntialiasing {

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
