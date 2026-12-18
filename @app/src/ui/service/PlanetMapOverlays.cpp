#include "planet-poi/fn/LayoutAtlasLabels.hpp"
#include "planet-poi/fn/ProjectPointsOfInterest.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-bolides/fn/ProjectBolideMapMarker.hpp"
#include "ui/planet/fn/BolideMapOverlay.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/MapOverlays.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <string_view>

namespace derivean::application::ui {
namespace {

using engine::planetPointOfInterest::PlanetPointOfInterestCatalog;
using engine::planetPointOfInterest::PointOfInterestCluster;

[[nodiscard]] const PointOfInterestCluster* findClusterContainingPoint(
    const std::vector<PointOfInterestCluster>& clusters, const PlanetPointOfInterestCatalog* catalog,
    std::string_view stableIdentifier) {
    if (catalog == nullptr || stableIdentifier.empty()) {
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
    if (!openPopoverPointIdentifier_.empty()) {
        openPopoverPointIdentifier_.clear();
        lastFocusedPopoverCatalogIndex_.reset();
        refreshMapOverlays();
    }
}

void DiagnosticHud::closeBolidePopover() {
    if (bolidePopoverOpen_) {
        bolidePopoverOpen_ = false;
        refreshMapOverlays();
    }
}

void DiagnosticHud::closeAllMapOverlays() {
    legendPanelVisible_ = false;
    mapLayersPanelVisible_ = false;
    openPopoverPointIdentifier_.clear();
    lastFocusedPopoverCatalogIndex_.reset();
    bolidePopoverOpen_ = false;
}

void DiagnosticHud::toggleLegendPanel() {
    legendPanelVisible_ = !legendPanelVisible_;
    if (legendPanelVisible_) {
        mapLayersPanelVisible_ = false;
    }
    refreshMapOverlays();
}

void DiagnosticHud::toggleMapLayersPanel() {
    mapLayersPanelVisible_ = !mapLayersPanelVisible_;
    if (mapLayersPanelVisible_) {
        legendPanelVisible_ = false;
    }
    refreshMapOverlays();
}

void DiagnosticHud::toggleAtlasLabels() {
    atlasLabelsVisible_ = !atlasLabelsVisible_;
    refreshMapOverlays();
}

void DiagnosticHud::updateMapOverlays(const PlanetFrame& frame) {
    lastPointOfInterestCatalog_ = frame.pointOfInterestCatalog;
    lastOverlayView_ = frame.view;
    lastUpcomingBolide_ = frame.upcomingBolide;
    lastEffectiveBolideTimestamp_ = frame.effectivePhysicalTimestamp;
    if (!lastUpcomingBolide_) {
        bolidePopoverOpen_ = false;
    }
    if (frame.selection && frame.selection->occupied && !frame.selection->isCentralCore) {
        lastSelectedColumnIndex_ = frame.selection->columnIndex;
    } else {
        lastSelectedColumnIndex_.reset();
    }
    refreshMapOverlays();
}

void DiagnosticHud::refreshMapOverlays() {
    if (document_ == nullptr) {
        return;
    }
    const bool inMapOrOrbital = globeAvailable_ && !setupVisible_ && (!surfaceModeActive_ || surfaceMapOverlayOpen_);
    if (!inMapOrOrbital) {
        visibleClusters_.clear();
        visibleAtlasLabels_.clear();
        incomingBolideMarkerVisible_ = false;
        renderAtlasLabelLayer(*document_, {}, false);
        renderPointOfInterestLayer(*document_, {}, {}, false);
        renderPointOfInterestPopover(*document_, nullptr, nullptr, 0.0, 0.0, false);
        renderIncomingBolideMarkerLayer(*document_, nullptr, nullptr, {}, 0.0, 0.0, false, false);
        renderIncomingBolidePopover(*document_, nullptr, nullptr, {}, 0.0, 0.0, false);
        renderLegendPanel(*document_, nullptr, pointOfInterestFilter_, atlasLabelsVisible_, bolideMarkersVisible_,
                          false, std::nullopt, false);
        renderMapLayersPanel(*document_, lastOverlayView_.layer, lastOverlayView_.vectorOverlay,
                             lastOverlayView_.flatMap, false);
        return;
    }

    const SDL_Rect viewport = planetViewport();
    const double safeDensity = static_cast<double>(displayDensityScale_ > 0.0f ? displayDensityScale_ : 1.0f);
    const double stageWidthLogical = static_cast<double>(viewport.w) / safeDensity;
    const double stageHeightLogical = static_cast<double>(viewport.h) / safeDensity;

    if (planet_ != nullptr) {
        lastOverlayView_ = planet_->view();
    }

    if (lastPointOfInterestCatalog_ != nullptr && !lastPointOfInterestCatalog_->pointsOfInterest.empty()) {
        const auto projected = engine::planetPointOfInterest::projectPointsOfInterest(
            *lastPointOfInterestCatalog_, pointOfInterestFilter_, lastOverlayView_, stageWidthLogical,
            stageHeightLogical);
        visibleClusters_ = engine::planetPointOfInterest::clusterProjectedPointsOfInterest(
            projected, *lastPointOfInterestCatalog_,
            engine::planetPointOfInterest::defaultPointOfInterestClusterRadiusPixels);
        const double leftClearance = legendPanelVisible_
                                         ? (stageWidthLogical < 768.0 ? 226.0 : 272.0)
                                         : (mapLayersPanelVisible_ ? (stageWidthLogical < 768.0 ? 216.0 : 260.0) : 0.0);
        const double leftClearanceBottom = legendPanelVisible_ ? 520.0 : (mapLayersPanelVisible_ ? 520.0 : 0.0);
        visibleAtlasLabels_ =
            engine::planetPointOfInterest::layoutAtlasLabels(projected, *lastPointOfInterestCatalog_, stageWidthLogical,
                                                             stageHeightLogical, leftClearance, leftClearanceBottom);
    } else {
        visibleClusters_.clear();
        visibleAtlasLabels_.clear();
    }

    const PointOfInterestCluster* activeCluster =
        findClusterContainingPoint(visibleClusters_, lastPointOfInterestCatalog_.get(), openPopoverPointIdentifier_);
    if (activeCluster == nullptr) {
        openPopoverPointIdentifier_.clear();
    }

    element(*document_, "toggleLegendPanel").SetClass("chosen", legendPanelVisible_);
    element(*document_, "toggleMapLayersPanel").SetClass("chosen", mapLayersPanelVisible_);

    renderAtlasLabelLayer(*document_, visibleAtlasLabels_, atlasLabelsVisible_);
    renderPointOfInterestLayer(*document_, visibleClusters_,
                               activeCluster != nullptr ? activeCluster->stableIdentifier : std::string_view{}, true);
    renderPointOfInterestPopover(*document_, lastPointOfInterestCatalog_.get(), activeCluster, stageWidthLogical,
                                 stageHeightLogical, surfaceModeActive_);

    std::optional<engine::surfaceBolides::ProjectedBolideMapMarker> projectedBolide{};
    if (lastUpcomingBolide_.has_value()) {
        projectedBolide = engine::surfaceBolides::projectBolideMapMarker(
            lastUpcomingBolide_->impactDirectionUnit, lastUpcomingBolide_->latitudeDegrees,
            lastUpcomingBolide_->longitudeDegrees, lastOverlayView_, stageWidthLogical, stageHeightLogical);
    }
    incomingBolideMarkerVisible_ =
        bolideMarkersVisible_ && lastUpcomingBolide_.has_value() && projectedBolide.has_value();
    if (!incomingBolideMarkerVisible_) {
        bolidePopoverOpen_ = false;
    }
    renderIncomingBolideMarkerLayer(*document_, lastUpcomingBolide_ ? &*lastUpcomingBolide_ : nullptr,
                                    projectedBolide ? &*projectedBolide : nullptr, lastEffectiveBolideTimestamp_,
                                    stageWidthLogical, stageHeightLogical, bolidePopoverOpen_,
                                    incomingBolideMarkerVisible_);
    renderIncomingBolidePopover(*document_, lastUpcomingBolide_ ? &*lastUpcomingBolide_ : nullptr,
                                projectedBolide ? &*projectedBolide : nullptr, lastEffectiveBolideTimestamp_,
                                stageWidthLogical, stageHeightLogical,
                                bolidePopoverOpen_ && incomingBolideMarkerVisible_);

    renderLegendPanel(*document_, lastPointOfInterestCatalog_.get(), pointOfInterestFilter_, atlasLabelsVisible_,
                      bolideMarkersVisible_, lastUpcomingBolide_.has_value(), lastSelectedColumnIndex_,
                      legendPanelVisible_);
    renderMapLayersPanel(*document_, lastOverlayView_.layer, lastOverlayView_.vectorOverlay, lastOverlayView_.flatMap,
                         mapLayersPanelVisible_);
    if (context_ != nullptr) {
        context_->Update();
    }
}

} // namespace derivean::application::ui
