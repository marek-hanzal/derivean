#include "planet/service/PlanetControl.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <array>
#include <charconv>
#include <string_view>

namespace derivean::application::ui {
namespace {

using engine::planetPointOfInterest::orderedPointOfInterestCategories;
using engine::planetPointOfInterest::PointOfInterestCategory;
using engine::planetPointOfInterest::pointOfInterestCategoryFromKey;
using engine::planetView::Layer;

constexpr std::array<std::pair<std::string_view, Layer>, 10> mapLayerActions{{
    {"mapLayer_natural", Layer::natural},
    {"mapLayer_elevation", Layer::elevation},
    {"mapLayer_crustalMotion", Layer::crustalMotion},
    {"mapLayer_crustalStrain", Layer::crustalStrain},
    {"mapLayer_temperature", Layer::temperature},
    {"mapLayer_iron", Layer::iron},
    {"mapLayer_pressure", Layer::pressure},
    {"mapLayer_density", Layer::density},
    {"mapLayer_liquid", Layer::liquid},
    {"mapLayer_gravity", Layer::gravity},
}};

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
    if (action == "toggleLegendPanel") {
        toggleLegendPanel();
        return true;
    }
    if (action == "closeLegendPanel") {
        legendPanelVisible_ = false;
        refreshMapOverlays();
        return true;
    }
    if (action == "toggleMapLayersPanel") {
        toggleMapLayersPanel();
        return true;
    }
    if (action == "closeMapLayersPanel") {
        mapLayersPanelVisible_ = false;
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
        if (planet_ == nullptr || !lastUpcomingBolide_.has_value()) {
            return;
        }
        auto outcome = planet_->watchUpcomingBolideImpact(*lastUpcomingBolide_);
        if (outcome) {
            surfaceModeActive_ = planet_->surfaceActive();
            surfaceMapOverlayOpen_ = planet_->surfaceMapOverlayOpen();
            closeAllMapOverlays();
            updateLayout();
        }
        setFeedback(outcome ? std::string{} : outcome.error());
    };
    if (action == "watchBolideImpact") {
        triggerWatchUpcomingBolide();
        return true;
    }
    if (action == "incomingBolidePin") {
        if (lastUpcomingBolide_.has_value()) {
            const std::uint64_t nowNanoseconds = SDL_GetTicksNS();
            constexpr std::uint64_t doubleClickWindowNanoseconds = 380'000'000U;
            const bool isDoubleActivation =
                lastBolidePinClickNanoseconds_ > 0U && nowNanoseconds >= lastBolidePinClickNanoseconds_ &&
                (nowNanoseconds - lastBolidePinClickNanoseconds_) <= doubleClickWindowNanoseconds;
            if (isDoubleActivation) {
                lastBolidePinClickNanoseconds_ = 0U;
                triggerWatchUpcomingBolide();
            } else {
                lastBolidePinClickNanoseconds_ = nowNanoseconds;
                openPopoverPointIdentifier_.clear();
                lastFocusedPopoverCatalogIndex_.reset();
                bolidePopoverOpen_ = !bolidePopoverOpen_;
                refreshMapOverlays();
            }
        }
        return true;
    }
    if (action == "poiFilterAll" || action == "poiFilterNone") {
        const bool enableAll = action == "poiFilterAll";
        for (const PointOfInterestCategory category : orderedPointOfInterestCategories) {
            pointOfInterestFilter_.setEnabled(category, enableAll);
        }
        bolideMarkersVisible_ = enableAll;
        if (!bolideMarkersVisible_) {
            bolidePopoverOpen_ = false;
        }
        refreshMapOverlays();
        return true;
    }
    if (action == "toggleBolideMarkers" || action == "poiFilter_bolides") {
        bolideMarkersVisible_ = !bolideMarkersVisible_;
        if (!bolideMarkersVisible_) {
            bolidePopoverOpen_ = false;
        }
        refreshMapOverlays();
        return true;
    }
    if (action.starts_with("poiFilter_")) {
        if (const auto category = pointOfInterestCategoryFromKey(std::string_view{action}.substr(10U)); category) {
            pointOfInterestFilter_.setEnabled(*category, !pointOfInterestFilter_.isEnabled(*category));
            refreshMapOverlays();
        }
        return true;
    }
    if (action == "toggleProjection" || action == "mapPanelProjection") {
        if (planet_ != nullptr) {
            auto outcome = planet_->toggleFlatMap();
            setFeedback(outcome ? std::string{} : outcome.error());
            refreshMapOverlays();
        }
        return true;
    }
    for (const auto& [identifier, layer] : mapLayerActions) {
        if (action == identifier) {
            if (planet_ != nullptr) {
                auto outcome = planet_->setLayer(layer);
                setFeedback(outcome ? std::string{} : outcome.error());
                refreshMapOverlays();
            }
            return true;
        }
    }
    if (const auto clusterIndex = parseIndexSuffix(action, "poiPin_"); clusterIndex) {
        if (*clusterIndex < visibleClusters_.size() && lastPointOfInterestCatalog_ != nullptr) {
            const auto& cluster = visibleClusters_[*clusterIndex];
            if (!cluster.memberIndices.empty()) {
                const auto& primaryPoint = lastPointOfInterestCatalog_->pointsOfInterest[cluster.memberIndices.front()];
                if (openPopoverPointIdentifier_ == primaryPoint.stableIdentifier) {
                    openPopoverPointIdentifier_.clear();
                } else {
                    openPopoverPointIdentifier_ = primaryPoint.stableIdentifier;
                    bolidePopoverOpen_ = false;
                }
                refreshMapOverlays();
            }
        }
        return true;
    }
    const auto travelToCatalogIndex = [this](std::size_t catalogIndex) {
        if (planet_ == nullptr || lastPointOfInterestCatalog_ == nullptr ||
            catalogIndex >= lastPointOfInterestCatalog_->pointsOfInterest.size()) {
            return;
        }
        auto outcome = planet_->travelToPointOfInterest(lastPointOfInterestCatalog_->pointsOfInterest[catalogIndex]);
        if (outcome) {
            surfaceModeActive_ = planet_->surfaceActive();
            surfaceMapOverlayOpen_ = planet_->surfaceMapOverlayOpen();
            closeAllMapOverlays();
            updateLayout();
        }
        setFeedback(outcome ? std::string{} : outcome.error());
    };
    if (const auto catalogIndex = parseIndexSuffix(action, "poiFocus_"); catalogIndex) {
        if (planet_ != nullptr && lastPointOfInterestCatalog_ != nullptr &&
            *catalogIndex < lastPointOfInterestCatalog_->pointsOfInterest.size()) {
            const auto& point = lastPointOfInterestCatalog_->pointsOfInterest[*catalogIndex];
            const std::uint64_t nowNanoseconds = SDL_GetTicksNS();
            constexpr std::uint64_t doubleClickWindowNanoseconds = 380'000'000U;
            const bool isDoubleActivation =
                lastFocusedPopoverCatalogIndex_ == *catalogIndex && lastFocusedPopoverNanoseconds_ > 0U &&
                nowNanoseconds >= lastFocusedPopoverNanoseconds_ &&
                (nowNanoseconds - lastFocusedPopoverNanoseconds_) <= doubleClickWindowNanoseconds;
            if (isDoubleActivation) {
                lastFocusedPopoverCatalogIndex_.reset();
                travelToCatalogIndex(*catalogIndex);
            } else {
                lastFocusedPopoverCatalogIndex_ = catalogIndex;
                lastFocusedPopoverNanoseconds_ = nowNanoseconds;
                openPopoverPointIdentifier_ = point.stableIdentifier;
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
        if (planet_ != nullptr && lastPointOfInterestCatalog_ != nullptr &&
            *catalogIndex < lastPointOfInterestCatalog_->pointsOfInterest.size()) {
            const auto& point = lastPointOfInterestCatalog_->pointsOfInterest[*catalogIndex];
            openPopoverPointIdentifier_.clear();
            auto outcome = planet_->focusPointOfInterest(point, false);
            setFeedback(outcome ? std::string{} : outcome.error());
            refreshMapOverlays();
        }
        return true;
    }
    return false;
}

} // namespace derivean::application::ui
