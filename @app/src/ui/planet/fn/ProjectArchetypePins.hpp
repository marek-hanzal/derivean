#pragma once

#include "planet-view/fn/ProjectPlanetMapMarker.hpp"
#include "planet-view/schema/View.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeCatalog.hpp"
#include "ui/schema/ProjectedArchetypePin.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <format>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::application::ui {

inline constexpr double minimumArchetypePinHemisphereDotProduct = 0.08;

[[nodiscard]] inline const char* archetypeDotStyleClass(
    engine::terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case engine::terrainArchetypes::ArchetypeIdentifier::Fallback:
        return "archetypeDotFallback";
    case engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean:
        return "archetypeDotMoltenSilicateOcean";
    case engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean:
        return "archetypeDotLiquidWaterOcean";
    case engine::terrainArchetypes::ArchetypeIdentifier::OrogenicFoldBelt:
        return "archetypeDotOrogenicFoldBelt";
    case engine::terrainArchetypes::ArchetypeIdentifier::StratifiedFluvialIncision:
        return "archetypeDotStratifiedFluvialIncision";
    case engine::terrainArchetypes::ArchetypeIdentifier::GlacialCryosphereTrough:
        return "archetypeDotGlacialCryosphereTrough";
    case engine::terrainArchetypes::ArchetypeIdentifier::JointedArenitePillarField:
        return "archetypeDotJointedArenitePillarField";
    case engine::terrainArchetypes::ArchetypeIdentifier::CarbonateCascadeTerrace:
        return "archetypeDotCarbonateCascadeTerrace";
    case engine::terrainArchetypes::ArchetypeIdentifier::HumusCanopyFloor:
        return "archetypeDotHumusCanopyFloor";
    }
    return "archetypeDotCustom";
}

[[nodiscard]] inline const char* archetypePinStyleClass(
    engine::terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case engine::terrainArchetypes::ArchetypeIdentifier::Fallback:
        return "archetypePinFallback";
    case engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean:
        return "archetypePinMoltenSilicateOcean";
    case engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean:
        return "archetypePinLiquidWaterOcean";
    case engine::terrainArchetypes::ArchetypeIdentifier::OrogenicFoldBelt:
        return "archetypePinOrogenicFoldBelt";
    case engine::terrainArchetypes::ArchetypeIdentifier::StratifiedFluvialIncision:
        return "archetypePinStratifiedFluvialIncision";
    case engine::terrainArchetypes::ArchetypeIdentifier::GlacialCryosphereTrough:
        return "archetypePinGlacialCryosphereTrough";
    case engine::terrainArchetypes::ArchetypeIdentifier::JointedArenitePillarField:
        return "archetypePinJointedArenitePillarField";
    case engine::terrainArchetypes::ArchetypeIdentifier::CarbonateCascadeTerrace:
        return "archetypePinCarbonateCascadeTerrace";
    case engine::terrainArchetypes::ArchetypeIdentifier::HumusCanopyFloor:
        return "archetypePinHumusCanopyFloor";
    }
    return "archetypePinCustom";
}

[[nodiscard]] inline std::string_view archetypeBadgeGlyph(
    engine::terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case engine::terrainArchetypes::ArchetypeIdentifier::Fallback:
        return "?";
    case engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean:
        return "M";
    case engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean:
        return "W";
    case engine::terrainArchetypes::ArchetypeIdentifier::OrogenicFoldBelt:
        return "A";
    case engine::terrainArchetypes::ArchetypeIdentifier::StratifiedFluvialIncision:
        return "C";
    case engine::terrainArchetypes::ArchetypeIdentifier::GlacialCryosphereTrough:
        return "G";
    case engine::terrainArchetypes::ArchetypeIdentifier::JointedArenitePillarField:
        return "P";
    case engine::terrainArchetypes::ArchetypeIdentifier::CarbonateCascadeTerrace:
        return "T";
    case engine::terrainArchetypes::ArchetypeIdentifier::HumusCanopyFloor:
        return "F";
    }
    return "A";
}

[[nodiscard]] inline std::string uppercaseAsciiLabel(std::string_view text) {
    std::string result;
    result.reserve(text.size());
    for (const char character : text) {
        result.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(character))));
    }
    return result;
}

[[nodiscard]] inline std::string formatSignedElevationLabel(double elevationMeters) {
    const double finiteMeters = std::isfinite(elevationMeters) ? elevationMeters : 0.0;
    if (std::abs(finiteMeters) >= 1000.0) {
        return std::format("{:+.1f} km", finiteMeters * 1.0e-3);
    }
    return std::format("{:+.0f} m", finiteMeters);
}

[[nodiscard]] inline std::string formatWaterDepthLabel(double waterDepthMeters) {
    const double finiteMeters = (std::isfinite(waterDepthMeters) && waterDepthMeters > 0.0) ? waterDepthMeters : 0.0;
    if (finiteMeters >= 1000.0) {
        return std::format("{:.1f} km", finiteMeters * 1.0e-3);
    }
    if (finiteMeters >= 0.5) {
        return std::format("{:.0f} m", finiteMeters);
    }
    return "Dry";
}

[[nodiscard]] inline std::string formatArchetypeCompactTelemetry(
    const engine::terrainArchetypes::PlanetArchetypePin& pin) {
    const double temperatureKelvin = std::isfinite(pin.surfaceTemperatureKelvin) ? pin.surfaceTemperatureKelvin : 0.0;
    const double meltPercentage =
        std::clamp((std::isfinite(pin.surfaceLiquidFraction) ? pin.surfaceLiquidFraction : 0.0) * 100.0, 0.0, 100.0);
    if (pin.identifier == engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean ||
        (meltPercentage >= 5.0 && temperatureKelvin >= 900.0)) {
        return std::format("{:.0f} K · {:.0f}% melt", temperatureKelvin, meltPercentage);
    }
    if (pin.identifier == engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean ||
        pin.waterDepthMeters >= 0.5) {
        return std::format("{} water", formatWaterDepthLabel(pin.waterDepthMeters));
    }
    return std::format("{} elevation", formatSignedElevationLabel(pin.elevationMeters));
}

[[nodiscard]] inline std::vector<ProjectedArchetypePin> projectArchetypePins(
    const engine::terrainArchetypes::PlanetArchetypeCatalog& catalog,
    const std::array<bool, engine::terrainArchetypes::archetypeIdentifierCount>& enabledArchetypes,
    const engine::planetView::View& view, double viewportWidthPixels, double viewportHeightPixels) {
    std::vector<ProjectedArchetypePin> projectedPins;
    if (!(viewportWidthPixels > 0.0) || !(viewportHeightPixels > 0.0) || catalog.pins.empty()) {
        return projectedPins;
    }
    const auto projectionContext = engine::planetView::buildPlanetMapMarkerProjectionContext(
        view, viewportWidthPixels, viewportHeightPixels, minimumArchetypePinHemisphereDotProduct, 0.08);
    projectedPins.reserve(catalog.pins.size());

    for (std::size_t catalogIndex = 0U; catalogIndex < catalog.pins.size(); ++catalogIndex) {
        const engine::terrainArchetypes::PlanetArchetypePin& pin = catalog.pins[catalogIndex];
        if (!enabledArchetypes[engine::terrainArchetypes::archetypeIdentifierIndex(pin.identifier)]) {
            continue;
        }
        const auto projectedMarker = engine::planetView::projectPlanetMapMarkerWithContext(
            projectionContext, pin.unitDirection, pin.latitudeDegrees, pin.longitudeDegrees);
        if (!projectedMarker.has_value()) {
            continue;
        }
        projectedPins.push_back(ProjectedArchetypePin{
            .catalogIndex = catalogIndex,
            .identifier = pin.identifier,
            .screenHorizontalPixels = projectedMarker->screenHorizontalPixels,
            .screenVerticalPixels = projectedMarker->screenVerticalPixels,
            .normalizedHorizontal = projectedMarker->normalizedHorizontal,
            .normalizedVertical = projectedMarker->normalizedVertical,
        });
    }
    return projectedPins;
}

} // namespace derivean::application::ui
