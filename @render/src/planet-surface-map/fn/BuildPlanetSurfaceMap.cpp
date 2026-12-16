#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "planet-surface-map/fn/BuildCoarseOrbitalExposureGrid.hpp"
#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::render::world {
namespace {

using ColorStops = std::array<glm::vec3, 5>;

[[nodiscard]] glm::vec3 sampleGradient(const ColorStops& stops, double fraction) noexcept {
    const float clamped = static_cast<float>(std::clamp(fraction, 0.0, 1.0));
    const float scaled = clamped * static_cast<float>(stops.size() - 1U);
    const auto lowerIndex = static_cast<std::size_t>(std::min<float>(scaled, static_cast<float>(stops.size() - 2U)));
    const float local = scaled - static_cast<float>(lowerIndex);
    return glm::mix(stops[lowerIndex], stops[lowerIndex + 1U], local);
}

// Perceptually ordered scientific palettes in sRGB for diagnostic overlays.
constexpr ColorStops thermalPalette{{
    {0.07f, 0.09f, 0.22f},
    {0.34f, 0.14f, 0.42f},
    {0.76f, 0.24f, 0.24f},
    {0.96f, 0.56f, 0.16f},
    {0.99f, 0.94f, 0.64f},
}};

constexpr ColorStops mineralPalette{{
    {0.18f, 0.22f, 0.28f},
    {0.31f, 0.40f, 0.47f},
    {0.56f, 0.58f, 0.52f},
    {0.78f, 0.66f, 0.44f},
    {0.92f, 0.85f, 0.68f},
}};

constexpr ColorStops pressurePalette{{
    {0.08f, 0.16f, 0.29f},
    {0.14f, 0.37f, 0.56f},
    {0.25f, 0.62f, 0.65f},
    {0.62f, 0.81f, 0.56f},
    {0.96f, 0.93f, 0.62f},
}};

constexpr ColorStops liquidPalette{{
    {0.12f, 0.15f, 0.20f},
    {0.38f, 0.19f, 0.16f},
    {0.74f, 0.26f, 0.12f},
    {0.95f, 0.52f, 0.14f},
    {0.99f, 0.89f, 0.48f},
}};

[[nodiscard]] PlanetSurfaceMapLayer buildDiagnosticLayer(std::string label, std::string unit,
                                                         const std::vector<double>& values, const ColorStops& palette) {
    PlanetSurfaceMapLayer layer{};
    layer.label = std::move(label);
    layer.unit = std::move(unit);
    if (values.empty()) {
        return layer;
    }
    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(values);
    layer.minimumValue = *minimumIterator;
    layer.maximumValue = *maximumIterator;
    const double span = layer.maximumValue - layer.minimumValue;
    layer.colorsAndScalars.resize(values.size());
    for (std::size_t index = 0U; index < values.size(); ++index) {
        const double normalized = span > 1.0e-12 ? ((values[index] - layer.minimumValue) / span) : 0.5;
        const glm::vec3 color = sampleGradient(palette, normalized);
        layer.colorsAndScalars[index] = glm::vec4{color, static_cast<float>(values[index])};
    }
    return layer;
}

} // namespace

std::shared_ptr<const PlanetSurfaceMap> buildPlanetSurfaceMap(const engine::planetRun::Snapshot& snapshot) {
    if (!engine::surfaceExplorer::hasValidSurfaceSnapshot(snapshot)) {
        return nullptr;
    }
    auto extracted = engine::surfaceExplorer::buildAuthoritativeCrustalReliefData(snapshot);
    if (!extracted.surfaceGrid || extracted.surfaceGrid->totalCellCount == 0U) {
        return nullptr;
    }

    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto& mantleGrid = *matter.grid;
    const auto& surfaceGrid = *extracted.surfaceGrid;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;

    auto surfaceMap = std::make_shared<PlanetSurfaceMap>();
    surfaceMap->grid = extracted.surfaceGrid;
    surfaceMap->visualRevision = fields.revision;
    surfaceMap->meanSurfaceRadiusMeters = extracted.meanSurfaceRadiusMeters;
    surfaceMap->surfaceAtmosphericPressureScale = 0.0;
    surfaceMap->naturalAlbedoAndTemperature.resize(cellCount);

    std::vector<double> temperatures(cellCount, 0.0);
    std::vector<double> ironFractions(cellCount, 0.0);
    std::vector<double> pressuresGigapascals(cellCount, 0.0);
    std::vector<double> densities(cellCount, 0.0);
    std::vector<double> liquidFractions(cellCount, 0.0);
    std::vector<double> gravities(cellCount, 0.0);

    std::vector<engine::surfaceExplorer::SurfaceColumnProperties> mantleProperties(mantleColumnCount);
    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        mantleProperties[columnIndex] = engine::surfaceExplorer::readSurfaceColumnProperties(snapshot, columnIndex);
    }

    double weightedTemperatureSum = 0.0;
    double solidAngleSum = 0.0;
    const bool mapFromMantle = extracted.usesCrustalSurfaceGrid && extracted.mantleMapping != nullptr &&
                               extracted.mantleMapping->surfaceCellCount == cellCount &&
                               extracted.mantleMapping->mantleColumnCount == mantleColumnCount;

    const bool hasOrbitalMacroImpacts = extracted.impactCatalog != nullptr && extracted.impactSpatialIndex != nullptr &&
                                        extracted.impactSpatialIndex->hasAnyActiveCraters &&
                                        !extracted.impactCatalog->macroCraters.empty();
    const bool hasStratigraphy =
        extracted.cellStratigraphy.size() == cellCount && extracted.cellPlasticDamages.size() == cellCount;
    std::vector<double> orbitalElevationsMeters = extracted.cellElevationsMeters;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double skinTemperatureKelvin = extracted.cellSurfaceTemperaturesKelvin[cellIndex];
        temperatures[cellIndex] = skinTemperatureKelvin;
        glm::vec3 cellAlbedo = extracted.cellTopMatteAlbedosRgb[cellIndex];
        if (hasOrbitalMacroImpacts) {
            // Fold authoritative large impact basins (D >= 25 km) into orbital globe relief & bright ejecta/strata.
            const auto impactSample = simulation::crustalImpacts::evaluateMacroImpactCratersAtDirection(
                *extracted.impactCatalog, *extracted.impactSpatialIndex, surfaceGrid.cellDirections[cellIndex],
                cellIndex, 25'000.0);
            orbitalElevationsMeters[cellIndex] += impactSample.elevationDeltaMeters;
            if (hasStratigraphy &&
                (impactSample.excavationDepthMeters > 0.0 || impactSample.ejectaThicknessMeters > 0.0 ||
                 impactSample.brecciaDamageBoost > 0.0)) {
                const float combinedDamage = static_cast<float>(
                    std::clamp(static_cast<double>(extracted.cellPlasticDamages[cellIndex]) +
                                   impactSample.brecciaDamageBoost *
                                       (1.0 - static_cast<double>(extracted.cellPlasticDamages[cellIndex])),
                               0.0, 1.0));
                const auto& strata = extracted.cellStratigraphy[cellIndex];
                std::array<glm::vec3, engine::surfaceExplorer::surfaceStratigraphyLayerCount> modulatedBands{};
                for (std::size_t slot = 0U; slot < modulatedBands.size(); ++slot) {
                    modulatedBands[slot] = engine::surfaceExplorer::modulateStratumMatteAlbedoRgb(
                        strata.layerMatteAlbedosRgb[slot], combinedDamage, static_cast<float>(skinTemperatureKelvin));
                }
                cellAlbedo = engine::surfaceExplorer::evaluateStratigraphicAlbedoAtExhumationDepth(
                    strata.upperLayerThicknessesMeters, modulatedBands, impactSample.excavationDepthMeters);
                if (impactSample.ejectaThicknessMeters > 0.0) {
                    const double ejectaOpacity = -std::expm1(-std::min(impactSample.ejectaThicknessMeters / 8.0, 24.0));
                    const glm::vec3 ejectaAlbedo =
                        engine::surfaceExplorer::evaluateStratigraphicAlbedoAtExhumationDepth(
                            strata.upperLayerThicknessesMeters, modulatedBands,
                            impactSample.excavatedEjectaStrataDepthMeters);
                    cellAlbedo = glm::mix(cellAlbedo, ejectaAlbedo, static_cast<float>(ejectaOpacity));
                }
            }
        }
        surfaceMap->naturalAlbedoAndTemperature[cellIndex] =
            glm::vec4{cellAlbedo, static_cast<float>(skinTemperatureKelvin)};

        if (mapFromMantle) {
            const auto& stencilColumns = extracted.mantleMapping->barycentricMantleColumns[cellIndex];
            const auto& stencilWeights = extracted.mantleMapping->barycentricMantleWeights[cellIndex];
            double iron = 0.0;
            double pressure = 0.0;
            double density = 0.0;
            double liquid = 0.0;
            double gravity = 0.0;
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const auto& properties = mantleProperties[stencilColumns[corner]];
                const double weight = stencilWeights[corner];
                iron += weight * properties.ironFraction;
                pressure += weight * properties.pressureGigapascals;
                density += weight * properties.densityKilogramsPerCubicMeter;
                liquid += weight * properties.liquidFraction;
                gravity += weight * properties.gravityMetersPerSecondSquared;
            }
            ironFractions[cellIndex] = iron;
            pressuresGigapascals[cellIndex] = pressure;
            densities[cellIndex] = density;
            liquidFractions[cellIndex] = liquid;
            gravities[cellIndex] = gravity;
        } else {
            const auto& properties = mantleProperties[cellIndex];
            ironFractions[cellIndex] = properties.ironFraction;
            pressuresGigapascals[cellIndex] = properties.pressureGigapascals;
            densities[cellIndex] = properties.densityKilogramsPerCubicMeter;
            liquidFractions[cellIndex] = properties.liquidFraction;
            gravities[cellIndex] = properties.gravityMetersPerSecondSquared;
        }

        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        weightedTemperatureSum += skinTemperatureKelvin * solidAngle;
        solidAngleSum += solidAngle;
    }

    surfaceMap->surfaceReliefGradientsAndElevations =
        computeGlobeReliefGradients(surfaceGrid, surfaceMap->meanSurfaceRadiusMeters, orbitalElevationsMeters);
    surfaceMap->coarseExposureLongitudeBins = orbitalExposureGridLongitudeBins;
    surfaceMap->coarseExposureSineLatitudeBins = orbitalExposureGridSineLatitudeBins;
    surfaceMap->coarseExposureLuminanceGrid =
        buildCoarseOrbitalExposureGrid(surfaceGrid, surfaceMap->naturalAlbedoAndTemperature);

    surfaceMap->meanSurfaceTemperatureKelvin = solidAngleSum > 0.0 ? (weightedTemperatureSum / solidAngleSum) : 1350.0;
    surfaceMap->temperatureLayer = buildDiagnosticLayer("Temperature", "K", temperatures, thermalPalette);
    surfaceMap->ironFractionLayer = buildDiagnosticLayer("Iron fraction", "", ironFractions, mineralPalette);
    surfaceMap->pressureLayer =
        buildDiagnosticLayer("Surface lid pressure", "GPa", pressuresGigapascals, pressurePalette);
    surfaceMap->densityLayer = buildDiagnosticLayer("Density", "kg/m^3", densities, mineralPalette);
    surfaceMap->liquidFractionLayer = buildDiagnosticLayer("Liquid melt fraction", "", liquidFractions, liquidPalette);
    surfaceMap->gravityLayer = buildDiagnosticLayer("Surface gravity", "m/s^2", gravities, pressurePalette);
    return surfaceMap;
}

} // namespace derivean::render::world
