#pragma once

#include "live-surface-time/constant/DayNightTimeScaleConstants.hpp"
#include "live-surface-time/schema/DayNightTimeScalePreset.hpp"

#include <RmlUi/Core/Element.h>
#include <array>
#include <string>

namespace derivean::application::ui {

// Cached RmlUi element handles, visibility states, and reusable string formatting buffers eliminating per-frame
// GetElementById lookups and temporary std::format allocations across the 3D surface HUD bar.
struct HudSurfaceStatusCacheState {
    bool elementsResolved = false;
    Rml::Element* localTerrainStatusElement = nullptr;
    Rml::Element* bolideCountdownPillElement = nullptr;
    Rml::Element* planetaryClockBarElement = nullptr;
    Rml::Element* planetaryClockPillElement = nullptr;
    Rml::Element* legendElement = nullptr;
    std::array<Rml::Element*, engine::liveSurfaceTime::dayNightTimeScaleDescriptors.size()> surfaceTimeScaleButtons{};

    bool hasCachedTimeScalePreset = false;
    engine::liveSurfaceTime::DayNightTimeScalePreset cachedTimeScalePreset =
        engine::liveSurfaceTime::defaultDayNightTimeScalePreset;
    bool hasCachedBolideVisible = false;
    bool cachedBolideVisible = false;
    bool hasCachedClockBarVisible = false;
    bool cachedClockBarVisible = false;
    bool hasCachedLegendVisible = false;
    bool cachedLegendVisible = false;
    bool hasCachedTerrainStatusText = false;
    bool hasCachedBolideSummaryText = false;
    bool hasCachedClockPillText = false;

    std::string formattedTerrainStatusBuffer;
    std::string lastTerrainStatusText;
    std::string lastBolideSummaryText;
    std::string formattedClockPillBuffer;
    std::string lastClockPillText;
    std::string encodedMarkupBuffer;
};

} // namespace derivean::application::ui
