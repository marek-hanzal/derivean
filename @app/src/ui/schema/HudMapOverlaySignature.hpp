#pragma once

#include "planet-poi/schema/PointOfInterestFilter.hpp"
#include "planet-view/schema/View.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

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
    bool archetypesPanelVisible = false;
    bool atlasLabelsVisible = false;
    bool archetypePinsVisible = false;
    bool archetypePinsMutedInPanel = false;
    bool bolideMarkersVisible = false;
    bool bolidePopoverOpen = false;
    int viewportX = 0;
    int viewportY = 0;
    int viewportWidth = 0;
    int viewportHeight = 0;
    float displayDensityScale = 1.0f;
    std::uint64_t catalogGeneration = 0U;
    std::uint64_t archetypeCatalogGeneration = 0U;
    std::array<bool, engine::planetPointOfInterest::pointOfInterestCategoryCount> enabledCategories{};
    std::array<bool, engine::terrainArchetypes::archetypeIdentifierCount> enabledArchetypes{};
    engine::planetView::View view{};
    std::string openPopoverPointIdentifier;
    std::string openArchetypePopoverPinIdentifier;
    bool hasUpcomingBolide = false;
    std::uint64_t upcomingBolideEventIdentifier = 0U;
    engine::surfaceBolides::ExactBolideTimestamp effectiveBolideTimestamp{};
    std::optional<std::uint32_t> legendSelectedColumnIndex;
    std::optional<std::uint32_t> archetypesSelectedColumnIndex;

    [[nodiscard]] bool operator==(const HudMapOverlaySignature&) const noexcept = default;
};

} // namespace derivean::application::ui
