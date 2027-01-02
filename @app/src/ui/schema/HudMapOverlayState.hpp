#pragma once

#include "planet-poi/schema/PlacedAtlasLabel.hpp"
#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-poi/schema/PointOfInterestCluster.hpp"
#include "planet-poi/schema/PointOfInterestFilter.hpp"
#include "planet-run/schema/SurfaceLandingAvailability.hpp"
#include "planet-view/schema/View.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeCatalog.hpp"
#include "ui/schema/HudMapOverlaySignature.hpp"
#include "ui/schema/ProjectedArchetypePin.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::application::ui {

struct HudMapOverlayState {
    engine::planetPointOfInterest::PointOfInterestFilter pointOfInterestFilter{
        .enabledCategories = {{false, false, false, false, false}},
    };
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> lastPointOfInterestCatalog;
    std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog> lastArchetypeCatalog;
    engine::planetView::View lastOverlayView{};
    std::vector<engine::planetPointOfInterest::PointOfInterestCluster> visibleClusters;
    std::vector<engine::planetPointOfInterest::PlacedAtlasLabel> visibleAtlasLabels;
    std::array<bool, engine::terrainArchetypes::archetypeIdentifierCount> enabledArchetypes = []() constexpr {
        std::array<bool, engine::terrainArchetypes::archetypeIdentifierCount> defaults{};
        defaults.fill(true);
        return defaults;
    }();
    std::vector<ProjectedArchetypePin> visibleArchetypePins;
    engine::stringIdentifier::StringIdentifier openPopoverPointIdentifier{};
    engine::stringIdentifier::StringIdentifier openArchetypePopoverPinIdentifier{};
    std::optional<std::size_t> lastFocusedPopoverCatalogIndex;
    std::uint64_t lastFocusedPopoverNanoseconds = 0U;
    std::optional<std::size_t> lastActivatedArchetypePinCatalogIndex;
    std::uint64_t lastActivatedArchetypePinNanoseconds = 0U;
    std::optional<engine::surfaceBolides::UpcomingBolideForecast> lastUpcomingBolide;
    engine::surfaceBolides::ExactBolideTimestamp lastEffectiveBolideTimestamp{};
    engine::planetRun::SurfaceLandingAvailability lastSurfaceLanding{};
    bool archetypePinsVisible = false;
    bool archetypePinsMutedInPanel = false;
    bool incomingBolideMarkerVisible = false;
    bool bolideMarkersVisible = false;
    bool bolidePopoverOpen = false;
    bool inspectionPinVisible = false;
    bool suppressInspectionPinAtPlayer = false;
    std::uint64_t lastBolidePinClickNanoseconds = 0U;
    std::uint64_t catalogGeneration = 0U;
    std::uint64_t archetypeCatalogGeneration = 0U;
    bool hasRenderedSignature = false;
    HudMapOverlaySignature lastRenderedSignature{};
};

} // namespace derivean::application::ui
