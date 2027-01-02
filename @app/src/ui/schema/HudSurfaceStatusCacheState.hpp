#pragma once

#include "live-surface-time/constant/DayNightTimeScaleConstants.hpp"
#include "live-surface-time/schema/DayNightTimeScalePreset.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"

#include <RmlUi/Core/Element.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <string>

namespace derivean::application::ui {

// Cached RmlUi element handles, visibility states, discrete-change keys, and reusable string formatting buffers
// eliminating per-frame GetElementById lookups, temporary std::format allocations, and redundant 60 Hz RmlUi relayout.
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

    bool hasCachedTerrainStatusDiscreteKey = false;
    std::uint64_t lastTerrainStatusRefreshNanoseconds = 0U;
    std::uint64_t lastBolideStatusRefreshNanoseconds = 0U;
    std::uint64_t cachedStatusRunIdentity = 0U;
    std::uint64_t cachedStatusLandingGeneration = 0U;
    const void* cachedStatusReliefPointer = nullptr;
    glm::dvec3 cachedStatusExplorerUpUnit{0.0, 0.0, 0.0};
    bool cachedStatusLiveTimePlaying = false;
    engine::liveSurfaceTime::DayNightTimeScalePreset cachedStatusTimeScalePreset =
        engine::liveSurfaceTime::defaultDayNightTimeScalePreset;
    std::size_t cachedStatusDayTimeJumpPresetIndex = 0U;
    bool cachedStatusFlying = false;
    int cachedStatusCruiseMetersPerSecondRounded = 0;
    render::world::SurfaceFlashlightMode cachedStatusFlashlightMode = render::world::SurfaceFlashlightMode::Off;
    bool cachedStatusClayGeometryMode = false;
    bool cachedStatusHasWater = false;
    bool cachedStatusHasSeaIce = false;

    bool hasCachedPlanetaryClockAge = false;
    std::int64_t cachedPlanetaryClockWholeYears = 0;
    std::string cachedPlanetaryClockAgeLabel;

    std::string formattedTerrainStatusBuffer;
    std::string lastTerrainStatusText;
    std::string lastBolideSummaryText;
    std::string formattedClockPillBuffer;
    std::string lastClockPillText;
};

} // namespace derivean::application::ui
