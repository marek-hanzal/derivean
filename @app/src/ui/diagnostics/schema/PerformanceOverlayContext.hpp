#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::application::ui {

struct PerformanceOverlayContext {
    bool surfaceModeActive = false;
    bool hasPlanet = false;
    bool clayGeometryMode = false;
    std::uint64_t planetSeed = 0U;
    std::uint32_t renderWidthPixels = 0U;
    std::uint32_t renderHeightPixels = 0U;
    std::uint32_t brickPoolUsedCount = 0U;
    std::uint32_t brickPoolCapacityCount = 0U;
    std::uint32_t activeMeshletCount = 0U;
    std::uint32_t activeSurfelCount = 0U;
    std::string_view dominantArchetypeLabel{};
    std::string_view buildCommitShortHash{};
};

} // namespace derivean::application::ui
