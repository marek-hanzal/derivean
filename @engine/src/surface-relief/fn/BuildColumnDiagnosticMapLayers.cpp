#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "surface-relief/fn/DiagnosticSurfacePalettes.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double minimumLogStrainRatePerSecond = -18.0;
constexpr double referenceUpperLogStrainRatePerSecond = -13.0;
constexpr double minimumStrainRatePerSecond = 1.0e-18;

[[nodiscard]] DiagnosticSurfaceLayerData buildScaledColumnFieldLayer(std::string label, std::string unit,
                                                                     std::span<const double> fieldValues,
                                                                     std::uint32_t cellCount, double scaleFactor,
                                                                     bool clampUnitRange,
                                                                     ScalarDiagnosticPalette palette) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = std::move(label);
    layer.unit = std::move(unit);
    const auto stops = detail::selectPaletteStops(palette);
    detail::fillLegendSwatchesFromStops(stops, layer.legendSwatchColors);
    if (cellCount == 0U) {
        return layer;
    }
    layer.colorsAndScalars.assign(cellCount, glm::vec4{stops.front(), 0.0f});
    if (fieldValues.size() != cellCount) {
        return layer;
    }

    const auto sanitizeScaledValue = [&](double rawValue) noexcept -> double {
        if (!std::isfinite(rawValue)) {
            return 0.0;
        }
        const double scaled = std::max(0.0, rawValue * scaleFactor);
        return clampUnitRange ? std::clamp(scaled, 0.0, 1.0) : scaled;
    };

    double rawMinimum = 0.0;
    double rawMaximum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double scaled = sanitizeScaledValue(fieldValues[cellIndex]);
        if (cellIndex == 0U) {
            rawMinimum = scaled;
            rawMaximum = scaled;
        } else {
            rawMinimum = std::min(rawMinimum, scaled);
            rawMaximum = std::max(rawMaximum, scaled);
        }
    }
    layer.minimumValue = rawMinimum;
    layer.maximumValue = rawMaximum;
    if (!(rawMaximum > 1.0e-12)) {
        return layer;
    }
    const double span = rawMaximum - rawMinimum;
    const double inverseSpan = span > 1.0e-12 ? (1.0 / span) : 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double scaled = sanitizeScaledValue(fieldValues[cellIndex]);
        const double normalized = inverseSpan > 0.0 ? std::clamp((scaled - rawMinimum) * inverseSpan, 0.0, 1.0) : 0.5;
        layer.colorsAndScalars[cellIndex] =
            glm::vec4{detail::sampleColorStops(stops, normalized), static_cast<float>(scaled)};
    }
    return layer;
}

} // namespace

DiagnosticSurfaceLayerData buildCrustalStrainDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                             std::uint32_t cellCount) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = "Crustal strain rate";
    layer.unit = "log10(1/s)";
    layer.minimumValue = minimumLogStrainRatePerSecond;
    layer.maximumValue = minimumLogStrainRatePerSecond;
    detail::fillLegendSwatchesFromStops(detail::strainAndDamageStops, layer.legendSwatchColors);
    if (cellCount == 0U) {
        return layer;
    }
    layer.colorsAndScalars.assign(
        cellCount, glm::vec4{detail::strainAndDamageStops.front(), static_cast<float>(minimumLogStrainRatePerSecond)});
    if (columns == nullptr || columns->strainRatePerSecond.size() != cellCount) {
        return layer;
    }

    double maximumObservedLogStrain = minimumLogStrainRatePerSecond;
    double minimumObservedLogStrain = referenceUpperLogStrainRatePerSecond;
    bool anyActiveStrain = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double rawRate = columns->strainRatePerSecond[cellIndex];
        if (std::isfinite(rawRate) && rawRate > minimumStrainRatePerSecond) {
            const double logRate = std::log10(rawRate);
            maximumObservedLogStrain = std::max(maximumObservedLogStrain, logRate);
            minimumObservedLogStrain = std::min(minimumObservedLogStrain, logRate);
            anyActiveStrain = true;
        }
    }
    const double upperLogRange = std::max(maximumObservedLogStrain, referenceUpperLogStrainRatePerSecond);
    const double inverseLogSpan = 1.0 / std::max(upperLogRange - minimumLogStrainRatePerSecond, 1.0);
    layer.minimumValue = anyActiveStrain ? std::max(minimumObservedLogStrain, minimumLogStrainRatePerSecond)
                                         : minimumLogStrainRatePerSecond;
    layer.maximumValue = anyActiveStrain ? maximumObservedLogStrain : minimumLogStrainRatePerSecond;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        double logStrain = minimumLogStrainRatePerSecond;
        double signal = 0.0;
        const double rawRate = columns->strainRatePerSecond[cellIndex];
        if (std::isfinite(rawRate) && rawRate > minimumStrainRatePerSecond) {
            logStrain = std::log10(rawRate);
            signal = std::clamp((logStrain - minimumLogStrainRatePerSecond) * inverseLogSpan, 0.0, 1.0);
        }
        layer.colorsAndScalars[cellIndex] =
            glm::vec4{detail::sampleColorStops(detail::strainAndDamageStops, signal), static_cast<float>(logStrain)};
    }
    return layer;
}

DiagnosticSurfaceLayerData buildLowerCrustBasaltDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                                std::uint32_t cellCount) {
    return buildScaledColumnFieldLayer("Lower crust (basalt)", "km",
                                       columns != nullptr ? std::span<const double>(columns->basaltThicknessMeters)
                                                          : std::span<const double>{},
                                       cellCount, 1.0e-3, false, ScalarDiagnosticPalette::BasaltCrust);
}

DiagnosticSurfaceLayerData buildUpperCrustFelsicDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                                std::uint32_t cellCount) {
    return buildScaledColumnFieldLayer("Upper crust (felsic)", "km",
                                       columns != nullptr ? std::span<const double>(columns->felsicThicknessMeters)
                                                          : std::span<const double>{},
                                       cellCount, 1.0e-3, false, ScalarDiagnosticPalette::FelsicCrust);
}

DiagnosticSurfaceLayerData buildThermalLithosphereDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount) {
    return buildScaledColumnFieldLayer("Thermal lithosphere", "km",
                                       columns != nullptr ? std::span<const double>(columns->lithosphereThicknessMeters)
                                                          : std::span<const double>{},
                                       cellCount, 1.0e-3, false, ScalarDiagnosticPalette::LithosphereThickness);
}

DiagnosticSurfaceLayerData buildPlasticDamageDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                             std::uint32_t cellCount) {
    return buildScaledColumnFieldLayer("Plastic damage", "",
                                       columns != nullptr ? std::span<const double>(columns->brittleDamage)
                                                          : std::span<const double>{},
                                       cellCount, 1.0, true, ScalarDiagnosticPalette::StrainAndDamage);
}

DiagnosticSurfaceLayerData buildCratonicKeelDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                            std::uint32_t cellCount) {
    return buildScaledColumnFieldLayer(
        "Cratonic keel", "km",
        columns != nullptr ? std::span<const double>(columns->cratonicKeelThicknessMeters) : std::span<const double>{},
        cellCount, 1.0e-3, false, ScalarDiagnosticPalette::CratonicKeel);
}

DiagnosticSurfaceLayerData buildSlabPullDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                        std::uint32_t cellCount) {
    return buildScaledColumnFieldLayer("Slab pull load", "t/m^2",
                                       columns != nullptr
                                           ? std::span<const double>(columns->slabPullLoadKilogramsPerSquareMeter)
                                           : std::span<const double>{},
                                       cellCount, 1.0e-3, false, ScalarDiagnosticPalette::SlabPull);
}

} // namespace derivean::engine::surfaceExplorer
