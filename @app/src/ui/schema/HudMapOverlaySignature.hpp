#pragma once

#include "planet-poi/schema/PointOfInterestFilter.hpp"
#include "planet-view/schema/View.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"

#include <array>
#include <cstdint>
#include <optional>
#include <string>

namespace derivean::application::ui {

// Complete value signature of the last rendered orbital/map overlay state so updateMapOverlays
// skips redundant POI projection, clustering, atlas layout, and RmlUi DOM updates when unchanged.
struct HudMapOverlaySignature {
    bool inMapOrOrbital = false;
    bool surfaceModeActive = false;
    bool legendPanelVisible = false;
    bool mapLayersPanelVisible = false;
    bool atlasLabelsVisible = false;
    bool bolideMarkersVisible = false;
    bool bolidePopoverOpen = false;
    int viewportX = 0;
    int viewportY = 0;
    int viewportWidth = 0;
    int viewportHeight = 0;
    float displayDensityScale = 1.0f;
    std::uint64_t catalogGeneration = 0U;
    std::array<bool, engine::planetPointOfInterest::pointOfInterestCategoryCount> enabledCategories{};
    engine::planetView::View view{};
    std::string openPopoverPointIdentifier;
    bool hasUpcomingBolide = false;
    std::uint64_t upcomingBolideEventIdentifier = 0U;
    engine::surfaceBolides::ExactBolideTimestamp effectiveBolideTimestamp{};
    std::optional<std::uint32_t> legendSelectedColumnIndex;

    [[nodiscard]] bool operator==(const HudMapOverlaySignature&) const noexcept = default;
};

} // namespace derivean::application::ui
