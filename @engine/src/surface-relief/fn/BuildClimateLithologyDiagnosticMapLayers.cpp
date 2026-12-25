#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "surface-relief/fn/DiagnosticSurfacePalettes.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr double maximumDisplayedBudykoAridityIndex = 10.0;

[[nodiscard]] DiagnosticSurfaceLayerData buildLogarithmicNonNegativeLayer(std::string label, std::string unit,
                                                                          std::span<const double> values,
                                                                          ScalarDiagnosticPalette palette) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = std::move(label);
    layer.unit = std::move(unit);
    const auto stops = detail::selectPaletteStops(palette);
    detail::fillLegendSwatchesFromStops(stops, layer.legendSwatchColors);
    if (values.empty()) {
        return layer;
    }
    layer.colorsAndScalars.assign(values.size(), glm::vec4{stops.front(), 0.0f});

    double maximumValue = 0.0;
    for (const double rawValue : values) {
        if (std::isfinite(rawValue) && rawValue > 0.0) {
            maximumValue = std::max(maximumValue, rawValue);
        }
    }
    layer.minimumValue = 0.0;
    layer.maximumValue = maximumValue;
    if (!(maximumValue > 1.0e-9)) {
        return layer;
    }

    const auto activeStops = stops.subspan(1U);
    const double maximumLogValue = std::log10(1.0 + maximumValue);
    const double inverseLogSpan = maximumLogValue > 1.0e-12 ? (1.0 / maximumLogValue) : 0.0;
    const std::size_t swatchCount = layer.legendSwatchColors.size();
    layer.legendSwatchColors[0U] = stops.front();
    for (std::size_t swatchIndex = 1U; swatchIndex < swatchCount; ++swatchIndex) {
        const double swatchValue =
            maximumValue * (static_cast<double>(swatchIndex) / static_cast<double>(swatchCount - 1U));
        const double normalized = std::clamp(std::log10(1.0 + swatchValue) * inverseLogSpan, 0.0, 1.0);
        layer.legendSwatchColors[swatchIndex] = detail::sampleColorStops(activeStops, normalized);
    }
    for (std::size_t cellIndex = 0U; cellIndex < values.size(); ++cellIndex) {
        const double value = (std::isfinite(values[cellIndex]) && values[cellIndex] > 0.0) ? values[cellIndex] : 0.0;
        if (value > 0.0) {
            const double normalized = std::clamp(std::log10(1.0 + value) * inverseLogSpan, 0.0, 1.0);
            layer.colorsAndScalars[cellIndex] =
                glm::vec4{detail::sampleColorStops(activeStops, normalized), static_cast<float>(value)};
        }
    }
    return layer;
}

} // namespace

DiagnosticSurfaceLayerData buildPrecipitationDiagnosticLayer(const SurfaceProcessReliefFields* processFields,
                                                             std::uint32_t cellCount) {
    if (cellCount == 0U) {
        return buildLogarithmicNonNegativeLayer("Precipitation", "mm/yr", {}, ScalarDiagnosticPalette::Precipitation);
    }
    constexpr double millimetersPerYearScale = 1'000.0 * simulation::chronology::secondsPerJulianYear;
    std::vector<double> precipitationMillimetersPerYear(cellCount, 0.0);
    if (processFields != nullptr && processFields->drainage.grossPrecipitationMetersPerSecond.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double rawRate =
                static_cast<double>(processFields->drainage.grossPrecipitationMetersPerSecond[cellIndex]);
            if (std::isfinite(rawRate) && rawRate > 0.0) {
                precipitationMillimetersPerYear[cellIndex] = rawRate * millimetersPerYearScale;
            }
        }
    }
    return buildLogarithmicNonNegativeLayer("Precipitation", "mm/yr", precipitationMillimetersPerYear,
                                            ScalarDiagnosticPalette::Precipitation);
}

DiagnosticSurfaceLayerData buildAridityDiagnosticLayer(const SurfaceProcessReliefFields* processFields,
                                                       std::uint32_t cellCount) {
    DiagnosticSurfaceLayerData layer{};
    layer.label = "Aridity (Budyko)";
    layer.unit = "";
    const auto stops = detail::selectPaletteStops(ScalarDiagnosticPalette::Aridity);
    detail::fillLegendSwatchesFromStops(stops, layer.legendSwatchColors);
    if (cellCount == 0U) {
        return layer;
    }
    layer.colorsAndScalars.assign(cellCount, glm::vec4{stops.front(), 0.0f});
    if (processFields == nullptr || processFields->drainage.budykoAridityIndex.size() != cellCount) {
        return layer;
    }

    double minimumObserved = maximumDisplayedBudykoAridityIndex;
    double maximumObserved = 0.0;
    std::vector<double> clampedAridity(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double rawValue = static_cast<double>(processFields->drainage.budykoAridityIndex[cellIndex]);
        const double clamped =
            std::isfinite(rawValue) ? std::clamp(rawValue, 0.0, maximumDisplayedBudykoAridityIndex) : 0.0;
        clampedAridity[cellIndex] = clamped;
        minimumObserved = std::min(minimumObserved, clamped);
        maximumObserved = std::max(maximumObserved, clamped);
    }
    layer.minimumValue = minimumObserved;
    layer.maximumValue = maximumObserved;
    if (!(maximumObserved > 1.0e-9)) {
        return layer;
    }
    const double minimumLog = std::log10(1.0 + minimumObserved);
    const double maximumLog = std::log10(1.0 + std::max(maximumObserved, minimumObserved));
    const double inverseLogSpan = (maximumLog - minimumLog) > 1.0e-12 ? (1.0 / (maximumLog - minimumLog)) : 0.0;
    if (inverseLogSpan > 0.0) {
        const std::size_t swatchCount = layer.legendSwatchColors.size();
        for (std::size_t swatchIndex = 0U; swatchIndex < swatchCount; ++swatchIndex) {
            const double fraction = static_cast<double>(swatchIndex) / static_cast<double>(swatchCount - 1U);
            const double swatchValue = minimumObserved + fraction * (maximumObserved - minimumObserved);
            const double normalized =
                std::clamp((std::log10(1.0 + swatchValue) - minimumLog) * inverseLogSpan, 0.0, 1.0);
            layer.legendSwatchColors[swatchIndex] = detail::sampleColorStops(stops, normalized);
        }
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double value = clampedAridity[cellIndex];
        const double normalized =
            inverseLogSpan > 0.0 ? std::clamp((std::log10(1.0 + value) - minimumLog) * inverseLogSpan, 0.0, 1.0) : 0.5;
        layer.colorsAndScalars[cellIndex] =
            glm::vec4{detail::sampleColorStops(stops, normalized), static_cast<float>(value)};
    }
    return layer;
}

DiagnosticSurfaceLayerData buildSedimentCoverDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                             std::uint32_t cellCount) {
    if (cellCount == 0U) {
        return buildLogarithmicNonNegativeLayer("Sediment cover", "m", {}, ScalarDiagnosticPalette::SedimentCover);
    }
    std::vector<double> thicknessesMeters(cellCount, 0.0);
    if (columns != nullptr && columns->grid && columns->grid->cellAreasSquareMeters.size() == cellCount) {
        const bool hasCoarse = columns->coarseSiliciclasticMassKilograms.size() == cellCount;
        const bool hasFine = columns->fineSiliciclasticMassKilograms.size() == cellCount;
        const bool hasCarbonate = columns->crustCarbonateCarbonDioxideMassKilograms.size() == cellCount;
        constexpr double coarseDensity = simulation::planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
        constexpr double fineDensity = simulation::planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
        constexpr double carbonateDensity = simulation::planetColumns::carbonateRockDensityKilogramsPerCubicMeter;
        constexpr double carbonateMassRatio =
            simulation::planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double area = columns->grid->cellAreasSquareMeters[cellIndex];
            if (!(std::isfinite(area) && area > 0.0)) {
                continue;
            }
            const double inverseArea = 1.0 / area;
            const double coarseMass =
                hasCoarse ? std::max(0.0, columns->coarseSiliciclasticMassKilograms[cellIndex]) : 0.0;
            const double fineMass = hasFine ? std::max(0.0, columns->fineSiliciclasticMassKilograms[cellIndex]) : 0.0;
            const double carbonateCarbonDioxideMass =
                hasCarbonate ? std::max(0.0, columns->crustCarbonateCarbonDioxideMassKilograms[cellIndex]) : 0.0;
            const double totalThicknessMeters =
                (coarseMass * inverseArea) / coarseDensity + (fineMass * inverseArea) / fineDensity +
                (carbonateCarbonDioxideMass * carbonateMassRatio * inverseArea) / carbonateDensity;
            if (std::isfinite(totalThicknessMeters) && totalThicknessMeters > 0.0) {
                thicknessesMeters[cellIndex] = totalThicknessMeters;
            }
        }
    }
    return buildLogarithmicNonNegativeLayer("Sediment cover", "m", thicknessesMeters,
                                            ScalarDiagnosticPalette::SedimentCover);
}

DiagnosticSurfaceLayerData buildVolcanicEdificesDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                                std::uint32_t cellCount) {
    if (cellCount == 0U) {
        return buildLogarithmicNonNegativeLayer("Volcanic edifices", "m", {},
                                                ScalarDiagnosticPalette::VolcanicEdifices);
    }
    std::vector<double> thicknessesMeters(cellCount, 0.0);
    if (columns != nullptr) {
        const bool hasMafic = columns->maficVolcanicEdificeThicknessMeters.size() == cellCount;
        const bool hasFelsic = columns->felsicVolcanicEdificeThicknessMeters.size() == cellCount;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double mafic = hasMafic && std::isfinite(columns->maficVolcanicEdificeThicknessMeters[cellIndex])
                                     ? std::max(0.0, columns->maficVolcanicEdificeThicknessMeters[cellIndex])
                                     : 0.0;
            const double felsic = hasFelsic && std::isfinite(columns->felsicVolcanicEdificeThicknessMeters[cellIndex])
                                      ? std::max(0.0, columns->felsicVolcanicEdificeThicknessMeters[cellIndex])
                                      : 0.0;
            thicknessesMeters[cellIndex] = mafic + felsic;
        }
    }
    return buildLogarithmicNonNegativeLayer("Volcanic edifices", "m", thicknessesMeters,
                                            ScalarDiagnosticPalette::VolcanicEdifices);
}

DiagnosticSurfaceLayerData buildGlacialErosionDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                              std::uint32_t cellCount) {
    if (cellCount == 0U) {
        return buildLogarithmicNonNegativeLayer("Glacial erosion", "m", {}, ScalarDiagnosticPalette::GlacialErosion);
    }
    std::vector<double> depthsMeters(cellCount, 0.0);
    if (columns != nullptr && columns->glacialErosionDepthMeters.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double depth = columns->glacialErosionDepthMeters[cellIndex];
            if (std::isfinite(depth) && depth > 0.0) {
                depthsMeters[cellIndex] = depth;
            }
        }
    }
    return buildLogarithmicNonNegativeLayer("Glacial erosion", "m", depthsMeters,
                                            ScalarDiagnosticPalette::GlacialErosion);
}

} // namespace derivean::engine::surfaceExplorer
