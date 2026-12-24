#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <span>
#include <utility>

namespace derivean::engine::surfaceExplorer {

inline constexpr glm::vec3 defaultMatteSurfaceAlbedoRgb{0.14f, 0.125f, 0.105f};

[[nodiscard]] inline bool hasValidPlanetarySurfaceRelief(const PlanetarySurfaceRelief& relief) noexcept {
    return relief.grid != nullptr && relief.grid->totalCellCount > 0U &&
           relief.cellColumns.size() == relief.grid->totalCellCount &&
           relief.cellElevationsMeters.size() == relief.grid->totalCellCount;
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

inline void refreshPlanetarySurfaceReliefBounds(PlanetarySurfaceRelief& relief) noexcept {
    if (relief.cellColumns.empty()) {
        relief.minimumTopLayer = 0;
        relief.maximumTopLayer = 0;
        relief.isUniformElevation = true;
        relief.isUniformTemperature = true;
        relief.isUniformAlbedo = true;
        relief.isUniformOpticalProperties = true;
        relief.hasSurfaceGaps = false;
        relief.hasPlasticDamage = false;
        relief.hasStratigraphy = false;
        return;
    }
    relief.minimumTopLayer = relief.cellColumns[0U].topLayer;
    relief.maximumTopLayer = relief.cellColumns[0U].topLayer;
    bool hasGaps = false;
    for (const SurfaceVoxelColumn& column : relief.cellColumns) {
        const bool gap = hasSurfaceGap(column);
        hasGaps = hasGaps || gap;
        const auto lowest = gap ? column.floorLayer : column.topLayer;
        relief.minimumTopLayer = std::min(relief.minimumTopLayer, lowest);
        relief.maximumTopLayer = std::max(relief.maximumTopLayer, column.topLayer);
    }
    relief.hasSurfaceGaps = hasGaps;
    relief.hasImpactCraters = relief.impactCatalog != nullptr && relief.impactSpatialIndex != nullptr &&
                              relief.impactSpatialIndex->hasAnyActiveCraters;
    const std::size_t cellCount = relief.cellColumns.size();
    relief.hasSolidifiedBasaltCrust =
        relief.cellSolidifiedBasaltCrustWeight.size() == cellCount &&
        std::ranges::any_of(relief.cellSolidifiedBasaltCrustWeight, [](float weight) noexcept {
            return weight > 1.0e-4f;
        });
    relief.hasAuthoritativeSurfaceWater =
        relief.hydrosphere.cellWaterDepthMeters.size() == cellCount &&
        relief.hydrosphere.cellWaterSurfaceElevationMeters.size() == cellCount &&
        std::ranges::any_of(relief.hydrosphere.cellWaterDepthMeters, [](float depth) noexcept {
            return depth > 0.0f;
        });
    relief.hasAuthoritativeSeaIce =
        relief.hasAuthoritativeSurfaceWater && relief.hydrosphere.cellSurfaceIceFraction.size() == cellCount &&
        relief.hydrosphere.cellSeaIceThicknessMeters.size() == cellCount &&
        std::ranges::any_of(relief.hydrosphere.cellSurfaceIceFraction, [](float fraction) noexcept {
            return fraction > 0.0f;
        });
    if (relief.hasAuthoritativeSurfaceWater) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (!(relief.hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f)) {
                continue;
            }
            double topSurfaceElevation = relief.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex];
            if (relief.hydrosphere.cellOceanSignificantWaveHeightMeters.size() == cellCount) {
                // Conservative envelope covering Airy shoaling (<= 2.2x) + constructive Stokes crests.
                topSurfaceElevation +=
                    2.2 * static_cast<double>(relief.hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex]);
            }
            if (relief.hasAuthoritativeSeaIce && relief.hydrosphere.cellSurfaceIceFraction[cellIndex] > 0.0f) {
                const double maximumFloatingThicknessMeters =
                    static_cast<double>(relief.hydrosphere.cellWaterDepthMeters[cellIndex]) /
                    simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
                const double inFloeIceThicknessMeters = std::min(
                    std::max(0.0, static_cast<double>(relief.hydrosphere.cellSeaIceThicknessMeters[cellIndex])) /
                        std::max(static_cast<double>(relief.hydrosphere.cellSurfaceIceFraction[cellIndex]), 0.05),
                    maximumFloatingThicknessMeters);
                const double freeboard =
                    std::min(inFloeIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio,
                             2.5) *
                    1.45;
                topSurfaceElevation += freeboard;
            }
            relief.maximumTopLayer =
                std::max(relief.maximumTopLayer, makeSurfaceVoxelColumn(topSurfaceElevation).topLayer);
        }
    }
    relief.isUniformElevation = !hasGaps && !relief.hasImpactCraters && !relief.hasSolidifiedBasaltCrust &&
                                !relief.hasAuthoritativeSurfaceWater && !relief.processFields.valid &&
                                relief.minimumTopLayer == relief.maximumTopLayer;

    relief.hasPlasticDamage = relief.cellPlasticDamages.size() == cellCount &&
                              std::ranges::any_of(relief.cellPlasticDamages, [](float damage) noexcept {
                                  return damage > 0.0f;
                              });
    relief.hasStratigraphy =
        relief.cellStratigraphy.size() == cellCount && relief.cellHorizonElevationsMeters.size() == cellCount;
    relief.hasAuthoritativeMoltenSurface =
        relief.cellMobileFluidDepthMeters.size() == cellCount && relief.cellLiquidMassFractions.size() == cellCount &&
        relief.cellSolidusTemperaturesKelvin.size() == cellCount &&
        relief.cellLiquidusTemperaturesKelvin.size() == cellCount &&
        relief.cellMeltPercolationThresholds.size() == cellCount &&
        relief.cellHasNearbyMoltenFluid.size() == cellCount &&
        std::ranges::any_of(relief.cellHasNearbyMoltenFluid, [](std::uint8_t flag) noexcept {
            return flag != 0U;
        });

    if (relief.cellSurfaceTemperaturesKelvin.empty()) {
        relief.isUniformTemperature = true;
    } else {
        const float firstTemperature = relief.cellSurfaceTemperaturesKelvin.front();
        relief.isUniformTemperature =
            std::ranges::all_of(relief.cellSurfaceTemperaturesKelvin, [&](float value) noexcept {
                return value == firstTemperature;
            });
    }

    if (relief.cellMatteAlbedoRgb.empty()) {
        relief.isUniformAlbedo = true;
    } else if (relief.hasImpactCraters || relief.hasSolidifiedBasaltCrust || relief.hasAuthoritativeSurfaceWater ||
               relief.processFields.valid || (relief.hasStratigraphy && !relief.isUniformElevation)) {
        relief.isUniformAlbedo = false;
    } else {
        const glm::vec3 firstAlbedo = relief.cellMatteAlbedoRgb.front();
        relief.isUniformAlbedo = std::ranges::all_of(relief.cellMatteAlbedoRgb, [&](const glm::vec3& value) noexcept {
            return value == firstAlbedo;
        });
    }
    if (relief.cellOpticalProperties.empty()) {
        relief.isUniformOpticalProperties =
            !relief.hasAuthoritativeSurfaceWater && !relief.hasAuthoritativeSeaIce && !relief.processFields.valid;
    } else {
        const SurfaceOpticalProperties firstOpticalProperties = relief.cellOpticalProperties.front();
        relief.isUniformOpticalProperties =
            !relief.hasAuthoritativeSurfaceWater && !relief.hasAuthoritativeSeaIce && !relief.processFields.valid &&
            std::ranges::all_of(relief.cellOpticalProperties, [&](const SurfaceOpticalProperties& value) noexcept {
                return surfaceOpticalPropertiesEqual(value, firstOpticalProperties);
            });
    }
}

[[nodiscard]] inline PlanetarySurfaceRelief buildPlanetarySurfaceRelief(
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid, double referenceRadiusMeters = 0.0,
    std::span<const double> cellElevationsMeters = {}, std::span<const double> cellSurfaceTemperaturesKelvin = {},
    std::span<const glm::vec3> cellMatteAlbedoRgb = {}, bool interpolateDelaunay = true,
    std::span<const double> cellHorizonElevationsMeters = {}, std::span<const float> cellPlasticDamages = {},
    std::span<const CellStratigraphySummary> cellStratigraphy = {}, bool usesCrustalSurfaceGrid = false,
    std::uint64_t sourceCrustalSurfaceRevision = 0U, std::span<const float> cellSlopeMagnitudes = {},
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterCatalog> impactCatalog = nullptr,
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterSpatialIndex> impactSpatialIndex = nullptr,
    std::uint64_t sourceRunIdentity = 0U, std::uint64_t sourceMatterRevision = 0U, std::uint64_t planetSeed = 0U) {
    PlanetarySurfaceRelief relief{};
    if (grid == nullptr || grid->totalCellCount == 0U) {
        return relief;
    }
    relief.grid = std::move(grid);
    relief.referenceRadiusMeters =
        referenceRadiusMeters > 0.0 ? referenceRadiusMeters : relief.grid->planetRadiusMeters;
    const std::size_t cellCount = relief.grid->totalCellCount;
    relief.characteristicCellSpacingMeters =
        relief.referenceRadiusMeters > 0.0
            ? relief.referenceRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount))
            : 0.0;
    relief.planetSeed = planetSeed;
    relief.sourceRunIdentity = sourceRunIdentity;
    relief.sourceMatterRevision = sourceMatterRevision;
    relief.sourceCrustalSurfaceRevision = sourceCrustalSurfaceRevision;
    relief.usesCrustalSurfaceGrid = usesCrustalSurfaceGrid;
    relief.interpolateDelaunay = interpolateDelaunay;
    relief.cellElevationsMeters.assign(cellCount, 0.0);
    relief.cellColumns.resize(cellCount);
    if (cellElevationsMeters.size() == cellCount) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double elevation =
                std::isfinite(cellElevationsMeters[cellIndex]) ? cellElevationsMeters[cellIndex] : 0.0;
            relief.cellElevationsMeters[cellIndex] = elevation;
            relief.cellColumns[cellIndex] = makeSurfaceVoxelColumn(elevation);
        }
    }
    if (cellSurfaceTemperaturesKelvin.size() == cellCount) {
        relief.cellSurfaceTemperaturesKelvin.resize(cellCount, 0.0f);
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double kelvin = cellSurfaceTemperaturesKelvin[cellIndex];
            const float temperatureFloat = (std::isfinite(kelvin) && kelvin > 0.0) ? static_cast<float>(kelvin) : 0.0f;
            relief.cellSurfaceTemperaturesKelvin[cellIndex] = std::isfinite(temperatureFloat) ? temperatureFloat : 0.0f;
        }
    }
    if (cellMatteAlbedoRgb.size() == cellCount) {
        relief.cellMatteAlbedoRgb.assign(cellMatteAlbedoRgb.begin(), cellMatteAlbedoRgb.end());
    } else {
        relief.cellMatteAlbedoRgb.assign(cellCount, defaultMatteSurfaceAlbedoRgb);
    }
    if (cellHorizonElevationsMeters.size() == cellCount) {
        relief.cellHorizonElevationsMeters.assign(cellHorizonElevationsMeters.begin(),
                                                  cellHorizonElevationsMeters.end());
    }
    if (cellPlasticDamages.size() == cellCount) {
        relief.cellPlasticDamages.resize(cellCount, 0.0f);
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const float damage = cellPlasticDamages[cellIndex];
            relief.cellPlasticDamages[cellIndex] = std::isfinite(damage) ? std::clamp(damage, 0.0f, 1.0f) : 0.0f;
        }
    }
    if (cellStratigraphy.size() == cellCount) {
        relief.cellStratigraphy.assign(cellStratigraphy.begin(), cellStratigraphy.end());
    }
    if (cellSlopeMagnitudes.size() == cellCount) {
        relief.cellSlopeMagnitudes.resize(cellCount, 0.0f);
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const float slope = cellSlopeMagnitudes[cellIndex];
            relief.cellSlopeMagnitudes[cellIndex] = (std::isfinite(slope) && slope > 0.0f) ? slope : 0.0f;
        }
    }
    relief.impactCatalog = std::move(impactCatalog);
    relief.impactSpatialIndex = std::move(impactSpatialIndex);
    refreshPlanetarySurfaceReliefBounds(relief);
    return relief;
}

} // namespace derivean::engine::surfaceExplorer
