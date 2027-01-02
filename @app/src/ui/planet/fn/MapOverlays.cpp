#include "ui/planet/fn/MapOverlays.hpp"

#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "planet/constant/PlanetLayers.hpp"
#include "ui/planet/fn/Elements.hpp"

#include <RmlUi/Core/StringUtilities.h>
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {
namespace {

using namespace engine::planetPointOfInterest;
using engine::planetView::Layer;

[[nodiscard]] const char* categoryStyleClass(PointOfInterestCategory category) noexcept {
    switch (category) {
    case PointOfInterestCategory::Volcano:
        return "poiVolcano";
    case PointOfInterestCategory::Fault:
        return "poiFault";
    case PointOfInterestCategory::Peak:
        return "poiPeak";
    case PointOfInterestCategory::Basin:
        return "poiBasin";
    case PointOfInterestCategory::Anomaly:
        return "poiAnomaly";
    }
    return "poiPeak";
}

[[nodiscard]] std::string formatCompactCoordinates(double latitudeDegrees, double longitudeDegrees) {
    return std::format("{:.1f}°{} {:.1f}°{}", std::abs(latitudeDegrees), latitudeDegrees >= 0.0 ? "N" : "S",
                       std::abs(longitudeDegrees), longitudeDegrees >= 0.0 ? "E" : "W");
}

[[nodiscard]] std::string uppercaseLabel(std::string_view text) {
    std::string result;
    result.reserve(text.size());
    for (const char character : text) {
        result.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(character))));
    }
    return result;
}

[[nodiscard]] double quantizeHalfStep(double value) noexcept {
    return std::round(value * 2.0) * 0.5;
}

} // namespace

void renderAtlasLabelLayer(Rml::ElementDocument& document, std::span<const PlacedAtlasLabel> labels, bool visible) {
    const bool hasContent = visible && !labels.empty();
    show(document, "atlasLabelLayer", hasContent);
    if (!hasContent) {
        markup(document, "atlasLabelLayer", "");
        return;
    }
    std::string content;
    content.reserve(labels.size() * 96U);
    for (const auto& labelItem : labels) {
        content += std::format("<div class='atlasLabel {}' style='left:{:.1f}dp;top:{:.1f}dp;'>{}</div>",
                               categoryStyleClass(labelItem.category), quantizeHalfStep(labelItem.screenLeftPixels),
                               quantizeHalfStep(labelItem.screenTopPixels),
                               Rml::StringUtilities::EncodeRml(labelItem.displayText));
    }
    markup(document, "atlasLabelLayer", content);
}

void renderPointOfInterestLayer(Rml::ElementDocument& document, std::span<const PointOfInterestCluster> clusters,
                                engine::stringIdentifier::StringIdentifier activeClusterIdentifier, bool visible) {
    const bool hasPins = visible && !clusters.empty();
    show(document, "poiLayer", hasPins);
    if (!hasPins) {
        markup(document, "poiLayer", "");
        return;
    }
    std::string content;
    content.reserve(clusters.size() * 112U);
    for (std::size_t index = 0U; index < clusters.size(); ++index) {
        const auto& cluster = clusters[index];
        const bool isCluster = cluster.memberIndices.size() > 1U;
        const bool isSelected =
            activeClusterIdentifier.isValid() && cluster.stableIdentifier == activeClusterIdentifier;
        const std::string badgeText = isCluster
                                          ? std::to_string(cluster.memberIndices.size())
                                          : std::string{pointOfInterestCategoryBadgeGlyph(cluster.primaryCategory)};
        content += std::format("<button id='poiPin_{}' class='poiPin {}{}{}' style='left:{:.1f}dp;top:{:.1f}dp;'>"
                               "{}</button>",
                               index, categoryStyleClass(cluster.primaryCategory), isCluster ? " poiCluster" : "",
                               isSelected ? " chosen" : "", quantizeHalfStep(cluster.screenHorizontalPixels),
                               quantizeHalfStep(cluster.screenVerticalPixels), badgeText);
    }
    markup(document, "poiLayer", content);
}

void renderPointOfInterestPopover(Rml::ElementDocument& document, const PlanetPointOfInterestCatalog* catalog,
                                  const PointOfInterestCluster* cluster, double stageWidthLogical,
                                  double stageHeightLogical, bool surfaceActive,
                                  const engine::planetRun::SurfaceLandingAvailability& surfaceLanding) {
    if (catalog == nullptr || cluster == nullptr || cluster->memberIndices.empty()) {
        show(document, "poiPopover", false);
        markup(document, "poiPopoverList", "");
        return;
    }

    const std::size_t memberCount = cluster->memberIndices.size();
    const std::string title = memberCount > 1U
                                  ? std::format("{} LANDMARKS", memberCount)
                                  : uppercaseLabel(pointOfInterestCategorySingularLabel(cluster->primaryCategory));
    label(document, "poiPopoverTitle", title);

    const bool landingLocked = !surfaceActive && !surfaceLanding.unlocked;
    const char* travelLabel = surfaceActive ? "Go" : (landingLocked ? "Locked" : "Land");
    const char* travelClass = landingLocked ? "poiTravelButton inactive" : "poiTravelButton";
    std::string rows;
    rows.reserve(memberCount * 220U);
    for (const std::size_t catalogIndex : cluster->memberIndices) {
        if (catalogIndex >= catalog->pointsOfInterest.size()) {
            continue;
        }
        const PlanetPointOfInterest& point = catalog->pointsOfInterest[catalogIndex];
        const std::string coordinatesText = formatCompactCoordinates(point.latitudeDegrees, point.longitudeDegrees);
        rows +=
            std::format("<div class='poiPopoverRow'>"
                        "<button id='poiFocus_{}' class='poiPopoverFocus'>"
                        "<div class='poiItemTop'><div class='poiDot {}'></div><div>{}</div></div>"
                        "<div class='poiItemMeta'>{} · {}</div>"
                        "</button>"
                        "<button id='poiTravel_{}' class='{}'>{}</button>"
                        "</div>",
                        catalogIndex, categoryStyleClass(point.category), Rml::StringUtilities::EncodeRml(point.title),
                        Rml::StringUtilities::EncodeRml(point.detailSummary),
                        Rml::StringUtilities::EncodeRml(coordinatesText), catalogIndex, travelClass, travelLabel);
    }
    if (landingLocked) {
        rows += std::format("<div class='popoverLockHint'>3D landing unlocks at 4.568 Gyr ({})</div>",
                            engine::planetRun::formatSurfaceLandingProgressLabel(surfaceLanding));
    }
    markup(document, "poiPopoverList", rows);

    const double popoverWidth = stageWidthLogical < 768.0 ? 230.0 : 284.0;
    const double estimatedHeight = std::min(270.0, 56.0 + static_cast<double>(memberCount) * 56.0);
    double popoverLeft = cluster->screenHorizontalPixels + 20.0;
    if (popoverLeft + popoverWidth > stageWidthLogical - 12.0) {
        popoverLeft = cluster->screenHorizontalPixels - 20.0 - popoverWidth;
    }
    popoverLeft = std::clamp(popoverLeft, 12.0, std::max(12.0, stageWidthLogical - popoverWidth - 12.0));
    const double popoverTop = std::clamp(cluster->screenVerticalPixels - 24.0, 44.0,
                                         std::max(44.0, stageHeightLogical - estimatedHeight - 12.0));

    auto& popover = element(document, "poiPopover");
    popover.SetProperty("left", std::format("{:.1f}dp", quantizeHalfStep(popoverLeft)));
    popover.SetProperty("top", std::format("{:.1f}dp", quantizeHalfStep(popoverTop)));
    show(document, "poiPopover", true);
}

void renderLegendPanel(Rml::ElementDocument& document, const PlanetPointOfInterestCatalog* catalog,
                       const PointOfInterestFilter& filter, bool atlasLabelsVisible, bool bolideMarkersVisible,
                       bool hasUpcomingBolide, bool visible) {
    element(document, "toggleAtlasLabels").SetClass("chosen", atlasLabelsVisible);
    show(document, "legendPanel", visible);
    if (!visible) {
        return;
    }

    std::array<std::size_t, pointOfInterestCategoryCount> categoryCounts{};
    if (catalog != nullptr) {
        for (const auto& point : catalog->pointsOfInterest) {
            ++categoryCounts[pointOfInterestCategoryIndex(point.category)];
        }
    }

    std::string filterMarkup;
    for (const PointOfInterestCategory category : orderedPointOfInterestCategories) {
        const std::size_t count = categoryCounts[pointOfInterestCategoryIndex(category)];
        const bool enabled = filter.isEnabled(category);
        filterMarkup +=
            std::format("<button id='poiFilter_{}' class='poiFilterRow{}{}'>"
                        "<div class='poiFilterLeft'><div class='poiDot {}'></div><div>{}</div></div>"
                        "<div class='poiCountBadge'>{}</div>"
                        "</button>",
                        pointOfInterestCategoryKey(category), enabled ? " chosen" : "",
                        count == 0U ? " emptyCategory" : "", categoryStyleClass(category),
                        Rml::StringUtilities::EncodeRml(std::string{pointOfInterestCategoryLabel(category)}), count);
    }
    const std::size_t bolideCount = hasUpcomingBolide ? 1U : 0U;
    filterMarkup +=
        std::format("<button id='poiFilter_bolides' class='poiFilterRow{}{}'>"
                    "<div class='poiFilterLeft'><div class='poiDot poiBolide'></div><div>Bolides</div></div>"
                    "<div class='poiCountBadge'>{}</div>"
                    "</button>",
                    bolideMarkersVisible ? " chosen" : "", bolideCount == 0U ? " emptyCategory" : "", bolideCount);
    markup(document, "legendCategoryFilters", filterMarkup);
}

void renderMapLayersPanel(Rml::ElementDocument& document, Layer activeLayer, bool flatMapActive, bool contoursVisible,
                          bool visible) {
    const char* shortcutSummary = flatMapActive
                                      ? "P Globe · R Reset · +/- Zoom · V Vectors · I Inspector · Esc Menu"
                                      : "P Flat Map · R Reset · +/- Zoom · V Vectors · I Inspector · Esc Menu";
    label(document, "shortcutStrip", shortcutSummary);
    element(document, "toggleContours").SetClass("chosen", contoursVisible);
    show(document, "mapLayersPanel", visible);
    if (!visible) {
        return;
    }
    for (const auto& [layer, layerKey] : mapDrawerLayers) {
        element(document, std::string{"mapLayer_"} + std::string{layerKey}).SetClass("chosen", activeLayer == layer);
    }
}

} // namespace derivean::application::ui
