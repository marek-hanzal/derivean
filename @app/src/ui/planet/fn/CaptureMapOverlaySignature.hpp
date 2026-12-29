#pragma once

#include "ui/schema/HudMapOverlaySignature.hpp"
#include "ui/schema/HudMapOverlayState.hpp"
#include "ui/schema/HudPanelVisibilityState.hpp"

#include <SDL3/SDL_rect.h>
#include <optional>

namespace derivean::application::ui {

[[nodiscard]] inline HudMapOverlaySignature captureMapOverlaySignature(const HudPanelVisibilityState& visibility,
                                                                       const HudMapOverlayState& overlay,
                                                                       const SDL_Rect& viewport,
                                                                       float displayDensityScale) {
    const bool inMapOrOrbital = visibility.globeAvailable && !visibility.setupVisible &&
                                (!visibility.surfaceModeActive || visibility.surfaceMapOverlayOpen);
    if (!inMapOrOrbital) {
        return HudMapOverlaySignature{.inMapOrOrbital = false};
    }
    const bool hasBolide = overlay.lastUpcomingBolide.has_value();
    const bool trackBolideTimestamp = hasBolide && overlay.bolideMarkersVisible;
    return HudMapOverlaySignature{
        .inMapOrOrbital = true,
        .surfaceModeActive = visibility.surfaceModeActive,
        .legendPanelVisible = visibility.legendPanelVisible,
        .mapLayersPanelVisible = visibility.mapLayersPanelVisible,
        .archetypesPanelVisible = visibility.archetypesPanelVisible,
        .atlasLabelsVisible = visibility.atlasLabelsVisible,
        .archetypePinsVisible = overlay.archetypePinsVisible,
        .archetypePinsMutedInPanel = overlay.archetypePinsMutedInPanel,
        .bolideMarkersVisible = overlay.bolideMarkersVisible,
        .bolidePopoverOpen = overlay.bolidePopoverOpen,
        .viewportX = viewport.x,
        .viewportY = viewport.y,
        .viewportWidth = viewport.w,
        .viewportHeight = viewport.h,
        .displayDensityScale = displayDensityScale,
        .catalogGeneration = overlay.catalogGeneration,
        .archetypeCatalogGeneration = overlay.archetypeCatalogGeneration,
        .enabledCategories = overlay.pointOfInterestFilter.enabledCategories,
        .enabledArchetypes = overlay.enabledArchetypes,
        .view = overlay.lastOverlayView,
        .openPopoverPointIdentifier = overlay.openPopoverPointIdentifier,
        .openArchetypePopoverPinIdentifier = overlay.openArchetypePopoverPinIdentifier,
        .hasUpcomingBolide = hasBolide,
        .upcomingBolideEventIdentifier = hasBolide ? overlay.lastUpcomingBolide->eventIdentifier : 0U,
        .effectiveBolideTimestamp = trackBolideTimestamp ? overlay.lastEffectiveBolideTimestamp
                                                         : engine::surfaceBolides::ExactBolideTimestamp{},
        .legendSelectedColumnIndex = visibility.legendPanelVisible ? overlay.lastSelectedColumnIndex : std::nullopt,
        .archetypesSelectedColumnIndex =
            visibility.archetypesPanelVisible ? overlay.lastSelectedColumnIndex : std::nullopt,
    };
}

} // namespace derivean::application::ui
