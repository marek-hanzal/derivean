#pragma once

#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <span>
#include <utility>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline bool hasValidPlanetarySurfaceRelief(const PlanetarySurfaceRelief& relief) noexcept {
    return relief.grid != nullptr && relief.grid->totalCellCount > 0U &&
           relief.cellColumns.size() == relief.grid->totalCellCount;
}

[[nodiscard]] inline SurfaceVoxelColumn makeSurfaceVoxelColumn(double elevationMeters) noexcept {
    if (!std::isfinite(elevationMeters)) {
        return {};
    }
    const double scaledLayers = elevationMeters * surfaceVoxelLayersPerMeter;
    const double clampedLayers = std::clamp(scaledLayers, static_cast<double>(std::numeric_limits<std::int32_t>::min()),
                                            static_cast<double>(std::numeric_limits<std::int32_t>::max()));
    return SurfaceVoxelColumn{
        .topLayer = static_cast<std::int32_t>(std::llround(clampedLayers)),
    };
}

[[nodiscard]] inline double surfaceVoxelColumnElevationMeters(const SurfaceVoxelColumn& column) noexcept {
    return column.topLayer * surfaceVoxelHeightMeters;
}

[[nodiscard]] inline PlanetarySurfaceRelief buildPlanetarySurfaceRelief(
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid,
    std::span<const double> cellElevationsMeters = {}, std::span<const double> cellSurfaceTemperaturesKelvin = {}) {
    PlanetarySurfaceRelief relief{};
    if (grid == nullptr || grid->totalCellCount == 0U) {
        return relief;
    }
    relief.grid = std::move(grid);
    const std::size_t cellCount = relief.grid->totalCellCount;
    relief.cellColumns.resize(cellCount);
    if (cellElevationsMeters.size() == cellCount) {
        relief.cellColumns[0U] = makeSurfaceVoxelColumn(cellElevationsMeters[0U]);
        relief.minimumTopLayer = relief.cellColumns[0U].topLayer;
        relief.maximumTopLayer = relief.cellColumns[0U].topLayer;
        for (std::size_t cellIndex = 1U; cellIndex < cellCount; ++cellIndex) {
            const SurfaceVoxelColumn column = makeSurfaceVoxelColumn(cellElevationsMeters[cellIndex]);
            relief.cellColumns[cellIndex] = column;
            relief.minimumTopLayer = std::min(relief.minimumTopLayer, column.topLayer);
            relief.maximumTopLayer = std::max(relief.maximumTopLayer, column.topLayer);
        }
        relief.isUniformElevation = relief.minimumTopLayer == relief.maximumTopLayer;
    } else {
        relief.minimumTopLayer = 0;
        relief.maximumTopLayer = 0;
        relief.isUniformElevation = true;
    }
    if (cellSurfaceTemperaturesKelvin.size() == cellCount) {
        relief.cellSurfaceTemperaturesKelvin.resize(cellCount, 0.0f);
        const auto sanitizeTemperature = [](double kelvin) noexcept {
            if (!std::isfinite(kelvin) || kelvin <= 0.0) {
                return 0.0f;
            }
            const float temperatureFloat = static_cast<float>(kelvin);
            return std::isfinite(temperatureFloat) ? temperatureFloat : 0.0f;
        };
        const float firstTemperature = sanitizeTemperature(cellSurfaceTemperaturesKelvin[0U]);
        relief.cellSurfaceTemperaturesKelvin[0U] = firstTemperature;
        bool uniformTemperature = true;
        for (std::size_t cellIndex = 1U; cellIndex < cellCount; ++cellIndex) {
            const float temperature = sanitizeTemperature(cellSurfaceTemperaturesKelvin[cellIndex]);
            relief.cellSurfaceTemperaturesKelvin[cellIndex] = temperature;
            uniformTemperature = uniformTemperature && temperature == firstTemperature;
        }
        relief.isUniformTemperature = uniformTemperature;
    } else {
        relief.isUniformTemperature = true;
    }
    return relief;
}

inline void refreshPlanetarySurfaceReliefBounds(PlanetarySurfaceRelief& relief) noexcept {
    if (relief.cellColumns.empty()) {
        relief.minimumTopLayer = 0;
        relief.maximumTopLayer = 0;
        relief.isUniformElevation = true;
        return;
    }
    relief.minimumTopLayer = relief.cellColumns[0U].topLayer;
    relief.maximumTopLayer = relief.cellColumns[0U].topLayer;
    for (const SurfaceVoxelColumn& column : relief.cellColumns) {
        relief.minimumTopLayer = std::min(relief.minimumTopLayer, column.topLayer);
        relief.maximumTopLayer = std::max(relief.maximumTopLayer, column.topLayer);
    }
    relief.isUniformElevation = relief.minimumTopLayer == relief.maximumTopLayer;
    if (relief.cellSurfaceTemperaturesKelvin.empty()) {
        relief.isUniformTemperature = true;
    } else {
        const float firstTemperature = relief.cellSurfaceTemperaturesKelvin.front();
        relief.isUniformTemperature = std::ranges::all_of(relief.cellSurfaceTemperaturesKelvin, [&](float value) {
            return value == firstTemperature;
        });
    }
}

[[nodiscard]] inline double readPlanetarySurfaceElevationMeters(const PlanetarySurfaceRelief& relief,
                                                                glm::dvec3 surfaceDirection) noexcept {
    if (!hasValidPlanetarySurfaceRelief(relief)) {
        return 0.0;
    }
    if (relief.isUniformElevation) {
        return surfaceVoxelColumnElevationMeters(relief.cellColumns.front());
    }
    const std::uint32_t cellIndex = simulation::sphere::locateVoronoiCell(
        *relief.grid, {surfaceDirection.x, surfaceDirection.y, surfaceDirection.z});
    return cellIndex < relief.cellColumns.size() ? surfaceVoxelColumnElevationMeters(relief.cellColumns[cellIndex])
                                                 : 0.0;
}

} // namespace derivean::engine::surfaceExplorer
