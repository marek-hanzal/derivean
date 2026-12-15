#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <limits>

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
    auto [minIterator, maxIterator] = std::ranges::minmax_element(values);
    layer.minimumValue = *minIterator;
    layer.maximumValue = *maxIterator;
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
    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto& grid = *matter.grid;
    const std::uint32_t columnCount = grid.totalCellCount;

    auto surfaceMap = std::make_shared<PlanetSurfaceMap>();
    surfaceMap->grid = matter.grid;
    surfaceMap->visualRevision = fields.revision;
    surfaceMap->meanSurfaceRadiusMeters = matter.reference.meanSurfaceRadiusMeters;
    surfaceMap->surfaceAtmosphericPressureScale = 0.0;
    surfaceMap->naturalAlbedoAndTemperature.resize(columnCount);

    std::vector<double> elevationsMeters(columnCount, 0.0);
    std::vector<double> temperatures(columnCount, 0.0);
    std::vector<double> ironFractions(columnCount, 0.0);
    std::vector<double> pressuresGpa(columnCount, 0.0);
    std::vector<double> densities(columnCount, 0.0);
    std::vector<double> liquidFractions(columnCount, 0.0);
    std::vector<double> gravities(columnCount, 0.0);

    double weightedTemperatureSum = 0.0;
    double solidAngleSum = 0.0;

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const auto properties = engine::surfaceExplorer::readSurfaceColumnProperties(snapshot, column);
        elevationsMeters[column] = properties.elevationMeters;
        temperatures[column] = properties.temperatureKelvin;
        ironFractions[column] = properties.ironFraction;
        pressuresGpa[column] = properties.pressureGigapascals;
        densities[column] = properties.densityKilogramsPerCubicMeter;
        liquidFractions[column] = properties.liquidFraction;
        gravities[column] = properties.gravityMetersPerSecondSquared;
        surfaceMap->naturalAlbedoAndTemperature[column] =
            glm::vec4{properties.matteAlbedoRgb, static_cast<float>(properties.temperatureKelvin)};

        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        weightedTemperatureSum += properties.temperatureKelvin * solidAngle;
        solidAngleSum += solidAngle;
    }

    surfaceMap->surfaceReliefGradientsAndElevations =
        computeGlobeReliefGradients(grid, surfaceMap->meanSurfaceRadiusMeters, elevationsMeters);

    surfaceMap->meanSurfaceTemperatureKelvin = solidAngleSum > 0.0 ? (weightedTemperatureSum / solidAngleSum) : 1350.0;
    surfaceMap->temperatureLayer = buildDiagnosticLayer("Temperature", "K", temperatures, thermalPalette);
    surfaceMap->ironFractionLayer = buildDiagnosticLayer("Iron fraction", "", ironFractions, mineralPalette);
    surfaceMap->pressureLayer = buildDiagnosticLayer("Surface lid pressure", "GPa", pressuresGpa, pressurePalette);
    surfaceMap->densityLayer = buildDiagnosticLayer("Density", "kg/m^3", densities, mineralPalette);
    surfaceMap->liquidFractionLayer = buildDiagnosticLayer("Liquid melt fraction", "", liquidFractions, liquidPalette);
    surfaceMap->gravityLayer = buildDiagnosticLayer("Surface gravity", "m/s^2", gravities, pressurePalette);
    return surfaceMap;
}

} // namespace derivean::render::world
