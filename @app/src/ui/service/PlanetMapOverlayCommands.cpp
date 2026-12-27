#include "planet/constant/PlanetLayers.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <charconv>
#include <string_view>

namespace derivean::application::ui {
namespace {

using engine::planetPointOfInterest::orderedPointOfInterestCategories;
using engine::planetPointOfInterest::PointOfInterestCategory;
using engine::planetPointOfInterest::pointOfInterestCategoryFromKey;

[[nodiscard]] std::optional<std::size_t> parseIndexSuffix(std::string_view value, std::string_view prefix) {
    if (!value.starts_with(prefix)) {
        return std::nullopt;
    }
    const std::string_view tail = value.substr(prefix.size());
    if (tail.empty()) {
        return std::nullopt;
    }
    std::size_t parsed = 0U;
    const auto [pointer, errorCode] = std::from_chars(tail.data(), tail.data() + tail.size(), parsed);
    if (errorCode != std::errc{} || pointer != tail.data() + tail.size()) {
        return std::nullopt;
    }
    return parsed;
}

} // namespace

bool DiagnosticHud::handleMapOverlayAction(const std::string& action) {
    auto& overlay = mapOverlay_;
    if (action == "toggleLegendPanel") {
        toggleLegendPanel();
        return true;
    }
    if (action == "closeLegendPanel") {
        panelVisibility_.legendPanelVisible = false;
        refreshMapOverlays();
        return true;
    }
    if (action == "toggleMapLayersPanel") {
        toggleMapLayersPanel();
        return true;
    }
    if (action == "closeMapLayersPanel") {
        panelVisibility_.mapLayersPanelVisible = false;
        refreshMapOverlays();
        return true;
    }
    if (action == "toggleAtlasLabels") {
        toggleAtlasLabels();
        return true;
    }
    if (action == "closePoiPopover") {
        closePointOfInterestPopover();
        return true;
    }
    if (action == "closeBolidePopover") {
        closeBolidePopover();
        return true;
    }
    const auto triggerWatchUpcomingBolide = [this]() {
        if (planet_ == nullptr || !mapOverlay_.lastUpcomingBolide.has_value()) {
            return;
        }
        auto outcome = planet_->requestWatchUpcomingBolideImpact(*mapOverlay_.lastUpcomingBolide);
        if (outcome) {
            if (planet_->surfaceActive() && !planet_->surfaceMapOverlayOpen()) {
                panelVisibility_.surfaceModeActive = true;
                panelVisibility_.surfaceMapOverlayOpen = false;
                closeAllMapOverlays();
                updateLayout();
            } else {
                closeBolidePopover();
            }
        }
        setFeedback(outcome ? std::string{} : outcome.error());
    };
    if (action == "watchBolideImpact") {
        triggerWatchUpcomingBolide();
        return true;
    }
    if (action == "incomingBolidePin") {
        if (overlay.lastUpcomingBolide.has_value()) {
            const std::uint64_t nowNanoseconds = SDL_GetTicksNS();
            constexpr std::uint64_t doubleClickWindowNanoseconds = 380'000'000U;
            const bool isDoubleActivation =
                overlay.lastBolidePinClickNanoseconds > 0U && nowNanoseconds >= overlay.lastBolidePinClickNanoseconds &&
                (nowNanoseconds - overlay.lastBolidePinClickNanoseconds) <= doubleClickWindowNanoseconds;
            if (isDoubleActivation) {
                overlay.lastBolidePinClickNanoseconds = 0U;
                triggerWatchUpcomingBolide();
            } else {
                overlay.lastBolidePinClickNanoseconds = nowNanoseconds;
                overlay.openPopoverPointIdentifier.clear();
                overlay.lastFocusedPopoverCatalogIndex.reset();
                overlay.bolidePopoverOpen = !overlay.bolidePopoverOpen;
                refreshMapOverlays();
            }
        }
        return true;
    }
    if (action == "poiFilterAll" || action == "poiFilterNone") {
        const bool enableAll = action == "poiFilterAll";
        for (const PointOfInterestCategory category : orderedPointOfInterestCategories) {
            overlay.pointOfInterestFilter.setEnabled(category, enableAll);
        }
        overlay.bolideMarkersVisible = enableAll;
        if (!overlay.bolideMarkersVisible) {
            overlay.bolidePopoverOpen = false;
        }
        refreshMapOverlays();
        return true;
    }
    if (action == "toggleBolideMarkers" || action == "poiFilter_bolides") {
        overlay.bolideMarkersVisible = !overlay.bolideMarkersVisible;
        if (!overlay.bolideMarkersVisible) {
            overlay.bolidePopoverOpen = false;
        }
        refreshMapOverlays();
        return true;
    }
    if (action.starts_with("poiFilter_")) {
        if (const auto category = pointOfInterestCategoryFromKey(std::string_view{action}.substr(10U)); category) {
            overlay.pointOfInterestFilter.setEnabled(*category, !overlay.pointOfInterestFilter.isEnabled(*category));
            refreshMapOverlays();
        }
        return true;
    }
    if (action == "toggleProjection") {
        if (planet_ != nullptr) {
            auto outcome = planet_->toggleFlatMap();
            setFeedback(outcome ? std::string{} : outcome.error());
            refreshMapOverlays();
        }
        return true;
    }
    if (action.starts_with("mapLayer_")) {
        if (const auto layer = findPlanetLayerByKey(std::string_view{action}.substr(9U)); layer) {
            if (planet_ != nullptr) {
                auto outcome = planet_->setLayer(*layer);
                setFeedback(outcome ? std::string{} : outcome.error());
                refreshMapOverlays();
            }
            return true;
        }
    }
    if (action.starts_with("mapVector_")) {
        if (const auto vectorOverlay = findPlanetVectorOverlayByKey(std::string_view{action}.substr(10U));
            vectorOverlay) {
            if (planet_ != nullptr) {
                auto outcome = planet_->setVectorOverlay(*vectorOverlay);
                setFeedback(outcome ? std::string{} : outcome.error());
                refreshMapOverlays();
            }
            return true;
        }
    }
    if (const auto clusterIndex = parseIndexSuffix(action, "poiPin_"); clusterIndex) {
        if (*clusterIndex < overlay.visibleClusters.size() && overlay.lastPointOfInterestCatalog != nullptr) {
            const auto& cluster = overlay.visibleClusters[*clusterIndex];
            if (!cluster.memberIndices.empty()) {
                const auto& primaryPoint =
                    overlay.lastPointOfInterestCatalog->pointsOfInterest[cluster.memberIndices.front()];
                if (overlay.openPopoverPointIdentifier == primaryPoint.stableIdentifier) {
                    overlay.openPopoverPointIdentifier.clear();
                } else {
                    overlay.openPopoverPointIdentifier = primaryPoint.stableIdentifier;
                    overlay.bolidePopoverOpen = false;
                }
                refreshMapOverlays();
            }
        }
        return true;
    }
    const auto travelToCatalogIndex = [this](std::size_t catalogIndex) {
        if (planet_ == nullptr || mapOverlay_.lastPointOfInterestCatalog == nullptr ||
            catalogIndex >= mapOverlay_.lastPointOfInterestCatalog->pointsOfInterest.size()) {
            return;
        }
        auto outcome =
            planet_->travelToPointOfInterest(mapOverlay_.lastPointOfInterestCatalog->pointsOfInterest[catalogIndex]);
        if (outcome) {
            panelVisibility_.surfaceModeActive = planet_->surfaceActive();
            panelVisibility_.surfaceMapOverlayOpen = planet_->surfaceMapOverlayOpen();
            closeAllMapOverlays();
            updateLayout();
        }
        setFeedback(outcome ? std::string{} : outcome.error());
    };
    if (const auto catalogIndex = parseIndexSuffix(action, "poiFocus_"); catalogIndex) {
        if (planet_ != nullptr && overlay.lastPointOfInterestCatalog != nullptr &&
            *catalogIndex < overlay.lastPointOfInterestCatalog->pointsOfInterest.size()) {
            const auto& point = overlay.lastPointOfInterestCatalog->pointsOfInterest[*catalogIndex];
            const std::uint64_t nowNanoseconds = SDL_GetTicksNS();
            constexpr std::uint64_t doubleClickWindowNanoseconds = 380'000'000U;
            const bool isDoubleActivation =
                overlay.lastFocusedPopoverCatalogIndex == *catalogIndex && overlay.lastFocusedPopoverNanoseconds > 0U &&
                nowNanoseconds >= overlay.lastFocusedPopoverNanoseconds &&
                (nowNanoseconds - overlay.lastFocusedPopoverNanoseconds) <= doubleClickWindowNanoseconds;
            if (isDoubleActivation) {
                overlay.lastFocusedPopoverCatalogIndex.reset();
                travelToCatalogIndex(*catalogIndex);
            } else {
                overlay.lastFocusedPopoverCatalogIndex = catalogIndex;
                overlay.lastFocusedPopoverNanoseconds = nowNanoseconds;
                overlay.openPopoverPointIdentifier = point.stableIdentifier;
                auto outcome = planet_->focusPointOfInterest(point, true);
                setFeedback(outcome ? std::string{} : outcome.error());
                refreshMapOverlays();
            }
        }
        return true;
    }
    if (const auto catalogIndex = parseIndexSuffix(action, "poiTravel_"); catalogIndex) {
        travelToCatalogIndex(*catalogIndex);
        return true;
    }
    if (const auto catalogIndex = parseIndexSuffix(action, "legendPoi_"); catalogIndex) {
        if (planet_ != nullptr && overlay.lastPointOfInterestCatalog != nullptr &&
            *catalogIndex < overlay.lastPointOfInterestCatalog->pointsOfInterest.size()) {
            const auto& point = overlay.lastPointOfInterestCatalog->pointsOfInterest[*catalogIndex];
            overlay.openPopoverPointIdentifier.clear();
            auto outcome = planet_->focusPointOfInterest(point, false);
            setFeedback(outcome ? std::string{} : outcome.error());
            refreshMapOverlays();
        }
        return true;
    }
    return false;
}

} // namespace derivean::application::ui
