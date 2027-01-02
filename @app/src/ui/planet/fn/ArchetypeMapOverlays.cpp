#include "ui/planet/fn/ArchetypeMapOverlays.hpp"

#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/MapOverlayFormatting.hpp"
#include "ui/planet/fn/ProjectArchetypePins.hpp"

#include <RmlUi/Core/StringUtilities.h>
#include <algorithm>
#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

using namespace engine::terrainArchetypes;

void renderArchetypePinLayer(Rml::ElementDocument& document, const PlanetArchetypeCatalog* catalog,
                             std::span<const ProjectedArchetypePin> projectedPins,
                             engine::stringIdentifier::StringIdentifier activePinIdentifier, bool visible) {
    const bool hasVisiblePins = visible && catalog != nullptr && !projectedPins.empty();
    show(document, "archetypePinLayer", hasVisiblePins);
    if (!hasVisiblePins) {
        markup(document, "archetypePinLayer", "");
        return;
    }

    std::string content;
    content.reserve(projectedPins.size() * 128U);
    for (std::size_t visibleIndex = 0U; visibleIndex < projectedPins.size(); ++visibleIndex) {
        const ProjectedArchetypePin& projected = projectedPins[visibleIndex];
        if (projected.catalogIndex >= catalog->pins.size()) {
            continue;
        }
        const PlanetArchetypePin& pin = catalog->pins[projected.catalogIndex];
        const bool isSelected = activePinIdentifier.isValid() && pin.stableIdentifier == activePinIdentifier;
        content +=
            std::format("<button id='archetypePin_{}' class='archetypePin {}{}' "
                        "style='left:{:.1f}dp;top:{:.1f}dp;'>{}</button>",
                        visibleIndex, archetypePinStyleClass(pin.identifier), isSelected ? " chosen" : "",
                        quantizeOverlayPixels(projected.screenHorizontalPixels),
                        quantizeOverlayPixels(projected.screenVerticalPixels), archetypeBadgeGlyph(pin.identifier));
    }
    markup(document, "archetypePinLayer", content);
}

void renderArchetypePopover(Rml::ElementDocument& document, const PlanetArchetypeCatalog* catalog,
                            const ProjectedArchetypePin* activePin, double stageWidthLogical, double stageHeightLogical,
                            bool surfaceActive, const engine::planetRun::SurfaceLandingAvailability& surfaceLanding,
                            bool visible) {
    if (!visible || catalog == nullptr || activePin == nullptr || activePin->catalogIndex >= catalog->pins.size()) {
        show(document, "archetypePopover", false);
        markup(document, "archetypePopoverBody", "");
        return;
    }

    const PlanetArchetypePin& pin = catalog->pins[activePin->catalogIndex];
    label(document, "archetypePopoverTitle", uppercaseAsciiLabel(archetypeIdentifierDisplayLabel(pin.identifier)));

    const std::string coordinatesText = formatGeographicCoordinatesLabel(pin.latitudeDegrees, pin.longitudeDegrees);
    const std::string elevationText = formatSignedElevationLabel(pin.elevationMeters);
    const double temperatureKelvin = std::isfinite(pin.surfaceTemperatureKelvin) ? pin.surfaceTemperatureKelvin : 0.0;
    const std::string waterDepthText = formatWaterDepthLabel(pin.waterDepthMeters);
    const double meltPercentage =
        std::clamp((std::isfinite(pin.surfaceLiquidFraction) ? pin.surfaceLiquidFraction : 0.0) * 100.0, 0.0, 100.0);

    std::string bodyMarkup = std::format(
        "<div class='archetypeTelemetryRow'><div class='caption'>Coordinates</div><div class='number'>{}</div></div>"
        "<div class='archetypeTelemetryRow'><div class='caption'>Elevation</div><div class='number'>{}</div></div>"
        "<div class='archetypeTelemetryRow'><div class='caption'>Temperature</div>"
        "<div class='number'>{:.0f} K</div></div>"
        "<div class='archetypeTelemetryRow'><div class='caption'>Water depth</div><div class='number'>{}</div></div>"
        "<div class='archetypeTelemetryRow'><div class='caption'>Surface melt</div>"
        "<div class='number'>{:.0f}%</div></div>",
        Rml::StringUtilities::EncodeRml(coordinatesText), Rml::StringUtilities::EncodeRml(elevationText),
        temperatureKelvin, Rml::StringUtilities::EncodeRml(waterDepthText), meltPercentage);
    if (pin.isFallback) {
        bodyMarkup += "<div class='archetypeTelemetryRow'><div class='caption'>Coverage</div>"
                      "<div class='number warm'>Fallback (uncovered)</div></div>";
    }
    const bool landingLocked = !surfaceActive && !surfaceLanding.unlocked;
    if (landingLocked) {
        bodyMarkup +=
            std::format("<button id='archetypeTravel_{}' class='archetypeTravelButton inactive'>"
                        "3D unlocks at 4.568 Gyr ({})</button>",
                        activePin->catalogIndex, engine::planetRun::formatSurfaceLandingProgressLabel(surfaceLanding));
    } else {
        bodyMarkup += std::format("<button id='archetypeTravel_{}' class='primary archetypeTravelButton'>"
                                  "{}</button>",
                                  activePin->catalogIndex, surfaceActive ? "Teleport here" : "Land here");
    }
    markup(document, "archetypePopoverBody", bodyMarkup);

    const double popoverWidth = stageWidthLogical < 768.0 ? 236.0 : 284.0;
    const double estimatedHeight = pin.isFallback ? 236.0 : 212.0;
    positionFloatingPopover(document, "archetypePopover", activePin->screenHorizontalPixels,
                            activePin->screenVerticalPixels, 20.0, 28.0, popoverWidth, estimatedHeight,
                            stageWidthLogical, stageHeightLogical);
    show(document, "archetypePopover", true);
}

void renderArchetypesPanel(Rml::ElementDocument& document, const PlanetArchetypeCatalog* catalog,
                           const std::array<bool, archetypeIdentifierCount>& enabledArchetypes,
                           bool effectivePinsVisible, bool visible) {
    label(document, "toggleArchetypePins", effectivePinsVisible ? "Pins On" : "Pins Off");
    element(document, "toggleArchetypePins").SetClass("chosen", effectivePinsVisible);
    show(document, "archetypesPanel", visible);
    if (!visible) {
        return;
    }

    auto& fallbackBanner = element(document, "archetypeFallbackBanner");
    if (catalog != nullptr && catalog->totalColumnCount > 0U) {
        const double fallbackPercentage = std::clamp(catalog->fallbackCoverageFraction * 100.0, 0.0, 100.0);
        const bool hasFallbackCoverage = catalog->fallbackColumnCount > 0U;
        label(document, "archetypeFallbackSummary", std::format("Fallback: {:.1f}%", fallbackPercentage));
        label(document, "archetypeFallbackColumns",
              std::format("{}/{} columns", catalog->fallbackColumnCount, catalog->totalColumnCount));
        fallbackBanner.SetClass("archetypeFallbackWarning", hasFallbackCoverage);
        fallbackBanner.SetClass("archetypeFallbackComplete", !hasFallbackCoverage);
    } else {
        label(document, "archetypeFallbackSummary", "Fallback: --");
        label(document, "archetypeFallbackColumns", "Waiting");
        fallbackBanner.SetClass("archetypeFallbackWarning", false);
        fallbackBanner.SetClass("archetypeFallbackComplete", false);
    }

    std::string filterMarkup;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const std::size_t slotIndex = archetypeIdentifierIndex(identifier);
        const PlanetArchetypeSummary summary =
            catalog != nullptr ? catalog->summaries[slotIndex] : PlanetArchetypeSummary{.identifier = identifier};
        const bool enabled = enabledArchetypes[slotIndex];
        const double coveragePercentage = std::clamp(summary.coverageFraction * 100.0, 0.0, 100.0);
        const bool highlightFallbackWarning = identifier == ArchetypeIdentifier::Fallback && summary.columnCount > 0U;
        filterMarkup += std::format(
            "<button id='archetypeFilter_{}' class='archetypeFilterRow{}{}{}'>"
            "<div class='archetypeFilterLeft'><div class='archetypeDot {}'></div>"
            "<div class='archetypeFilterLabel'>{}</div></div>"
            "<div class='archetypeFilterRight'><div class='archetypeCoverageBadge'>{:.1f}%</div>"
            "<div class='archetypeCountBadge'>{}</div></div></button>",
            archetypeIdentifierStableKey(identifier), enabled ? " chosen" : "",
            summary.columnCount == 0U ? " emptyCategory" : "",
            highlightFallbackWarning ? " archetypeFilterFallbackWarning" : "", archetypeDotStyleClass(identifier),
            Rml::StringUtilities::EncodeRml(std::string{archetypeIdentifierDisplayLabel(identifier)}),
            coveragePercentage, summary.pinCount);
    }
    markup(document, "archetypeCategoryFilters", filterMarkup);
}

} // namespace derivean::application::ui
