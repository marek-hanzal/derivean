#pragma once

#include <cstdint>
#include <optional>

namespace derivean::application::ui {

struct HudPanelVisibilityState {
    bool interactive = false;
    bool setupVisible = false;
    bool customSetup = false;
    bool homeMenuVisible = false;
    bool helpVisible = false;
    bool globeAvailable = false;
    bool surfaceModeActive = false;
    bool surfaceMapOverlayOpen = false;
    bool legendPanelVisible = false;
    bool mapLayersPanelVisible = false;
    bool archetypesPanelVisible = false;
    bool atlasLabelsVisible = false;
    bool inspectorVisible = false;
    bool surfaceInspectorVisible = false;
    bool performanceOverlayVisible = false;
    bool clayGeometryMode = false;
    std::uint64_t displayedRun = 0U;
    std::optional<std::uint64_t> displayedTarget;
};

} // namespace derivean::application::ui
