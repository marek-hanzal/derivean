#include "planet-poi/fn/LayoutAtlasLabels.hpp"
#include "planet-poi/fn/ProjectPointsOfInterest.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-bolides/fn/ProjectBolideMapMarker.hpp"
#include "ui/planet/fn/BolideMapOverlay.hpp"
#include "ui/planet/fn/CaptureMapOverlaySignature.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/InspectionPinOverlay.hpp"
#include "ui/planet/fn/MapOverlays.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>

namespace derivean::application::ui {
namespace {

using engine::planetPointOfInterest::PlanetPointOfInterestCatalog;
using engine::planetPointOfInterest::PointOfInterestCluster;

[[nodiscard]] const PointOfInterestCluster* findClusterContainingPoint(
    const std::vector<PointOfInterestCluster>& clusters, const PlanetPointOfInterestCatalog* catalog,
    engine::stringIdentifier::StringIdentifier stableIdentifier) noexcept {
    if (catalog == nullptr || stableIdentifier.isEmpty()) {
        return nullptr;
    }
    for (const auto& cluster : clusters) {
        for (const std::size_t catalogIndex : cluster.memberIndices) {
            if (catalogIndex < catalog->pointsOfInterest.size() &&
                catalog->pointsOfInterest[catalogIndex].stableIdentifier == stableIdentifier) {
                return &cluster;
            }
        }
    }
    return nullptr;
}

} // namespace

void DiagnosticHud::closePointOfInterestPopover() {
    if (mapOverlay_.openPopoverPointIdentifier.isValid()) {
        mapOverlay_.openPopoverPointIdentifier = {};
        mapOverlay_.lastFocusedPopoverCatalogIndex.reset();
        refreshMapOverlays();
    }
}

void DiagnosticHud::closeBolidePopover() {
    if (mapOverlay_.bolidePopoverOpen) {
        mapOverlay_.bolidePopoverOpen = false;
        refreshMapOverlays();
    }
}

void DiagnosticHud::closeAllMapOverlays() {
    panelVisibility_.legendPanelVisible = false;
    panelVisibility_.mapLayersPanelVisible = false;
    panelVisibility_.archetypesPanelVisible = false;
    mapOverlay_.openPopoverPointIdentifier = {};
    mapOverlay_.lastFocusedPopoverCatalogIndex.reset();
    mapOverlay_.openArchetypePopoverPinIdentifier = {};
    mapOverlay_.lastActivatedArchetypePinCatalogIndex.reset();
    mapOverlay_.bolidePopoverOpen = false;
    mapOverlay_.hasRenderedSignature = false;
}

void DiagnosticHud::toggleLegendPanel() {
    panelVisibility_.legendPanelVisible = !panelVisibility_.legendPanelVisible;
    if (panelVisibility_.legendPanelVisible) {
        panelVisibility_.mapLayersPanelVisible = false;
        panelVisibility_.archetypesPanelVisible = false;
    }
    refreshMapOverlays();
}

void DiagnosticHud::toggleMapLayersPanel() {
    panelVisibility_.mapLayersPanelVisible = !panelVisibility_.mapLayersPanelVisible;
    if (panelVisibility_.mapLayersPanelVisible) {
        panelVisibility_.legendPanelVisible = false;
        panelVisibility_.archetypesPanelVisible = false;
    }
    refreshMapOverlays();
}

void DiagnosticHud::toggleAtlasLabels() {
    panelVisibility_.atlasLabelsVisible = !panelVisibility_.atlasLabelsVisible;
    refreshMapOverlays();
}

void DiagnosticHud::updateMapOverlays(const PlanetFrame& frame) {
    if (mapOverlay_.lastPointOfInterestCatalog != frame.pointOfInterestCatalog) {
        if (planet_ != nullptr) {
            planet_->retireOffMainThread(std::move(mapOverlay_.lastPointOfInterestCatalog));
        }
        mapOverlay_.lastPointOfInterestCatalog = frame.pointOfInterestCatalog;
        ++mapOverlay_.catalogGeneration;
    }
    if (mapOverlay_.lastArchetypeCatalog != frame.archetypeCatalog) {
        if (planet_ != nullptr) {
            planet_->retireOffMainThread(std::move(mapOverlay_.lastArchetypeCatalog));
        }
        mapOverlay_.lastArchetypeCatalog = frame.archetypeCatalog;
        ++mapOverlay_.archetypeCatalogGeneration;
    }
    mapOverlay_.lastOverlayView = frame.view;
    mapOverlay_.lastUpcomingBolide = frame.upcomingBolide;
    mapOverlay_.lastEffectiveBolideTimestamp = frame.effectivePhysicalTimestamp;
    mapOverlay_.lastSurfaceLanding = frame.surfaceLanding;
    bool suppressInspectionPinAtPlayer = false;
    if (frame.surface.active && frame.surface.playerMarker.has_value() && frame.view.selection.has_value()) {
        const auto& selectionDirection = frame.view.selection->surfaceDirectionUnit;
        const auto& playerDirection = frame.surface.playerMarker->surfaceDirection;
        const double alignmentDot = selectionDirection.coordinateX * static_cast<double>(playerDirection.x) +
                                    selectionDirection.coordinateY * static_cast<double>(playerDirection.y) +
                                    selectionDirection.coordinateZ * static_cast<double>(playerDirection.z);
        suppressInspectionPinAtPlayer = alignmentDot > 0.999995;
    }
    mapOverlay_.suppressInspectionPinAtPlayer = suppressInspectionPinAtPlayer;
    if (!mapOverlay_.lastUpcomingBolide) {
        mapOverlay_.bolidePopoverOpen = false;
    }
    const auto nextSignature =
        captureMapOverlaySignature(panelVisibility_, mapOverlay_, planetViewport(), displayDensityScale_);
    if (mapOverlay_.hasRenderedSignature && nextSignature == mapOverlay_.lastRenderedSignature) {
        return;
    }
    refreshMapOverlays(false);
}

void DiagnosticHud::refreshMapOverlays(bool updateContext) {
    if (document_ == nullptr) {
        return;
    }
    const auto& visibility = panelVisibility_;
    auto& overlay = mapOverlay_;
    const SDL_Rect viewport = planetViewport();
    const bool inMapOrOrbital = visibility.globeAvailable && !visibility.setupVisible &&
                                (!visibility.surfaceModeActive || visibility.surfaceMapOverlayOpen);
    if (!inMapOrOrbital) {
        overlay.visibleClusters.clear();
        overlay.visibleAtlasLabels.clear();
        overlay.incomingBolideMarkerVisible = false;
        overlay.inspectionPinVisible = false;
        renderAtlasLabelLayer(*document_, {}, false);
        renderPointOfInterestLayer(*document_, {}, {}, false);
        renderPointOfInterestPopover(*document_, nullptr, nullptr, 0.0, 0.0, false, {});
        renderIncomingBolideMarkerLayer(*document_, nullptr, nullptr, {}, 0.0, 0.0, false, false);
        renderIncomingBolidePopover(*document_, nullptr, nullptr, {}, 0.0, 0.0, false, {}, false);
        static_cast<void>(renderInspectionPinLayer(*document_, overlay.lastOverlayView, 0.0, 0.0, false));
        renderLegendPanel(*document_, nullptr, overlay.pointOfInterestFilter, visibility.atlasLabelsVisible,
                          overlay.bolideMarkersVisible, false, false);
        renderMapLayersPanel(*document_, overlay.lastOverlayView.layer, overlay.lastOverlayView.flatMap,
                             overlay.lastOverlayView.showContours, false);
        refreshArchetypeMapOverlays(0.0, 0.0, false);
        overlay.lastRenderedSignature = captureMapOverlaySignature(visibility, overlay, viewport, displayDensityScale_);
        overlay.hasRenderedSignature = true;
        return;
    }

    const double safeDensity = static_cast<double>(displayDensityScale_ > 0.0f ? displayDensityScale_ : 1.0f);
    const double stageWidthLogical = static_cast<double>(viewport.w) / safeDensity;
    const double stageHeightLogical = static_cast<double>(viewport.h) / safeDensity;

    if (planet_ != nullptr) {
        overlay.lastOverlayView = planet_->view();
        overlay.lastSurfaceLanding = planet_->surfaceLandingAvailability();
    }

    if (overlay.lastPointOfInterestCatalog != nullptr &&
        !overlay.lastPointOfInterestCatalog->pointsOfInterest.empty()) {
        const auto projected = engine::planetPointOfInterest::projectPointsOfInterest(
            *overlay.lastPointOfInterestCatalog, overlay.pointOfInterestFilter, overlay.lastOverlayView,
            stageWidthLogical, stageHeightLogical);
        overlay.visibleClusters = engine::planetPointOfInterest::clusterProjectedPointsOfInterest(
            projected, *overlay.lastPointOfInterestCatalog,
            engine::planetPointOfInterest::defaultPointOfInterestClusterRadiusPixels);
        const double leftClearance =
            visibility.legendPanelVisible
                ? (stageWidthLogical < 768.0 ? 226.0 : 272.0)
                : (visibility.archetypesPanelVisible
                       ? (stageWidthLogical < 768.0 ? 236.0 : 292.0)
                       : (visibility.mapLayersPanelVisible ? (stageWidthLogical < 768.0 ? 216.0 : 260.0) : 0.0));
        const double leftClearanceBottom =
            visibility.legendPanelVisible
                ? 320.0
                : (visibility.archetypesPanelVisible ? 464.0 : (visibility.mapLayersPanelVisible ? 520.0 : 0.0));
        overlay.visibleAtlasLabels = engine::planetPointOfInterest::layoutAtlasLabels(
            projected, *overlay.lastPointOfInterestCatalog, stageWidthLogical, stageHeightLogical, leftClearance,
            leftClearanceBottom);
    } else {
        overlay.visibleClusters.clear();
        overlay.visibleAtlasLabels.clear();
    }

    const PointOfInterestCluster* activeCluster = findClusterContainingPoint(
        overlay.visibleClusters, overlay.lastPointOfInterestCatalog.get(), overlay.openPopoverPointIdentifier);
    if (activeCluster == nullptr) {
        overlay.openPopoverPointIdentifier = {};
    }

    element(*document_, "toggleLegendPanel").SetClass("chosen", visibility.legendPanelVisible);
    element(*document_, "toggleMapLayersPanel").SetClass("chosen", visibility.mapLayersPanelVisible);

    renderAtlasLabelLayer(*document_, overlay.visibleAtlasLabels, visibility.atlasLabelsVisible);
    renderPointOfInterestLayer(*document_, overlay.visibleClusters,
                               activeCluster != nullptr ? activeCluster->stableIdentifier
                                                        : engine::stringIdentifier::StringIdentifier{},
                               true);
    renderPointOfInterestPopover(*document_, overlay.lastPointOfInterestCatalog.get(), activeCluster, stageWidthLogical,
                                 stageHeightLogical, visibility.surfaceModeActive, overlay.lastSurfaceLanding);

    std::optional<engine::surfaceBolides::ProjectedBolideMapMarker> projectedBolide{};
    if (overlay.lastUpcomingBolide.has_value()) {
        projectedBolide = engine::surfaceBolides::projectBolideMapMarker(
            overlay.lastUpcomingBolide->impactDirectionUnit, overlay.lastUpcomingBolide->latitudeDegrees,
            overlay.lastUpcomingBolide->longitudeDegrees, overlay.lastOverlayView, stageWidthLogical,
            stageHeightLogical);
    }
    overlay.incomingBolideMarkerVisible =
        overlay.bolideMarkersVisible && overlay.lastUpcomingBolide.has_value() && projectedBolide.has_value();
    if (!overlay.incomingBolideMarkerVisible) {
        overlay.bolidePopoverOpen = false;
    }
    renderIncomingBolideMarkerLayer(*document_, overlay.lastUpcomingBolide ? &*overlay.lastUpcomingBolide : nullptr,
                                    projectedBolide ? &*projectedBolide : nullptr, overlay.lastEffectiveBolideTimestamp,
                                    stageWidthLogical, stageHeightLogical, overlay.bolidePopoverOpen,
                                    overlay.incomingBolideMarkerVisible);
    renderIncomingBolidePopover(*document_, overlay.lastUpcomingBolide ? &*overlay.lastUpcomingBolide : nullptr,
                                projectedBolide ? &*projectedBolide : nullptr, overlay.lastEffectiveBolideTimestamp,
                                stageWidthLogical, stageHeightLogical, visibility.surfaceModeActive,
                                overlay.lastSurfaceLanding,
                                overlay.bolidePopoverOpen && overlay.incomingBolideMarkerVisible);
    overlay.inspectionPinVisible = renderInspectionPinLayer(*document_, overlay.lastOverlayView, stageWidthLogical,
                                                            stageHeightLogical, !overlay.suppressInspectionPinAtPlayer);

    renderLegendPanel(*document_, overlay.lastPointOfInterestCatalog.get(), overlay.pointOfInterestFilter,
                      visibility.atlasLabelsVisible, overlay.bolideMarkersVisible,
                      overlay.lastUpcomingBolide.has_value(), visibility.legendPanelVisible);
    renderMapLayersPanel(*document_, overlay.lastOverlayView.layer, overlay.lastOverlayView.flatMap,
                         overlay.lastOverlayView.showContours, visibility.mapLayersPanelVisible);
    refreshArchetypeMapOverlays(stageWidthLogical, stageHeightLogical, true);
    overlay.lastRenderedSignature = captureMapOverlaySignature(visibility, overlay, viewport, displayDensityScale_);
    overlay.hasRenderedSignature = true;
    if (updateContext && context_ != nullptr) {
        context_->Update();
    }
}

} // namespace derivean::application::ui
