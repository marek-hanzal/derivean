#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SingleCrustalCellReliefSummary {
    double elevationMeters = 0.0;
    double horizonElevationMeters = 0.0;
    double skinTemperatureKelvin = 0.0;
    float plasticDamage = 0.0f;
    float slopeMagnitude = 0.0f;
    CellStratigraphySummary stratigraphy{};
    glm::vec3 topMatteAlbedoRgb{0.14f, 0.125f, 0.105f};
};

// Extracts authoritative per-cell elevation, one-ring horizon, smooth escarpment slope scale, rock competence, and
// 4-layer stratigraphy identically for both PlanetarySurfaceRelief construction and zero-allocation point sampling.
[[nodiscard]] inline SingleCrustalCellReliefSummary extractSingleCrustalCellReliefSummary(
    const simulation::crustalSurface::CrustalSurfaceState& crustalSurface,
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup, const SpeciesOpticalLookup& opticalLookup,
    double referenceRadiusMeters, std::uint32_t cellIndex) noexcept {
    SingleCrustalCellReliefSummary result{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellIndex >= cellCount || crustalSurface.surfaceElevationMeters.size() != cellCount) {
        return result;
    }

    const double centerElevation = std::isfinite(crustalSurface.surfaceElevationMeters[cellIndex])
                                       ? static_cast<double>(crustalSurface.surfaceElevationMeters[cellIndex])
                                       : 0.0;
    result.elevationMeters = centerElevation;

    const double skinKelvin = (cellIndex < crustalSurface.surfaceSkinTemperatureKelvin.size() &&
                               std::isfinite(crustalSurface.surfaceSkinTemperatureKelvin[cellIndex]) &&
                               crustalSurface.surfaceSkinTemperatureKelvin[cellIndex] > 0.0F)
                                  ? static_cast<double>(crustalSurface.surfaceSkinTemperatureKelvin[cellIndex])
                                  : 0.0;
    result.skinTemperatureKelvin = skinKelvin;

    const float damage =
        (cellIndex < crustalSurface.plasticDamage.size() && std::isfinite(crustalSurface.plasticDamage[cellIndex]))
            ? std::clamp(crustalSurface.plasticDamage[cellIndex], 0.0F, 1.0F)
            : 0.0F;
    result.plasticDamage = damage;

    double horizonElevation = centerElevation;
    double maximumRawSlope = 0.0;
    const double safeRadius = std::max(referenceRadiusMeters, 1.0);
    const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = surfaceGrid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= cellCount) {
            continue;
        }
        const double neighborElevation = std::isfinite(crustalSurface.surfaceElevationMeters[neighborIndex])
                                             ? static_cast<double>(crustalSurface.surfaceElevationMeters[neighborIndex])
                                             : 0.0;
        horizonElevation = std::max(horizonElevation, neighborElevation);
        const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
        if (edgeIndex < surfaceGrid.edges.size()) {
            const double centerDistanceMeters =
                safeRadius * std::max(surfaceGrid.edges[edgeIndex].centerArcRadians, 1.0e-12);
            maximumRawSlope =
                std::max(maximumRawSlope, std::abs(neighborElevation - centerElevation) / centerDistanceMeters);
        }
    }
    result.horizonElevationMeters = horizonElevation;
    result.slopeMagnitude = static_cast<float>(maximumRawSlope * (1.0 + 14.0 * static_cast<double>(damage)));

    using namespace simulation::crustalSurface;
    constexpr std::array<std::uint32_t, surfaceStratigraphyLayerCount> topDownLayerOrder{
        surfaceCapLayerIndex,
        upperCrustLayerIndex,
        lowerCrustLayerIndex,
        basementLayerIndex,
    };
    const double referenceMantleDensity = std::max(speciesLookup.defaultMantleDensityKilogramsPerCubicMeter, 1.0);
    for (std::size_t slot = 0U; slot < 3U; ++slot) {
        const std::uint32_t layerIndex = topDownLayerOrder[slot];
        const float rawThickness = crustalSurface.layerThicknessMeters[layerIndex][cellIndex];
        double exposedThickness =
            (std::isfinite(rawThickness) && rawThickness > 0.0F) ? static_cast<double>(rawThickness) : 0.0;
        if (slot > 0U && exposedThickness > 0.0) {
            const double layerDensity =
                computeLayerDensityKilogramsPerCubicMeter(crustalSurface, speciesLookup, layerIndex, cellIndex);
            const double subaerialFraction =
                std::clamp((referenceMantleDensity - layerDensity) / referenceMantleDensity, 0.08, 1.0);
            exposedThickness *= subaerialFraction;
        }
        result.stratigraphy.upperLayerThicknessesMeters[slot] = static_cast<float>(exposedThickness);
    }
    for (std::size_t slot = 0U; slot < surfaceStratigraphyLayerCount; ++slot) {
        const std::uint32_t layerIndex = topDownLayerOrder[slot];
        const std::uint8_t primaryKey = crustalSurface.layerPrimarySpeciesKeys[layerIndex][cellIndex];
        const std::uint8_t secondaryKey = crustalSurface.layerSecondarySpeciesKeys[layerIndex][cellIndex];
        const std::uint8_t secondaryByte = crustalSurface.layerSecondaryFractionBytes[layerIndex][cellIndex];
        result.stratigraphy.layerMatteAlbedosRgb[slot] =
            evaluateMixedSpeciesMatteAlbedoRgb(opticalLookup, primaryKey, secondaryKey, secondaryByte);
        result.stratigraphy.layerCompetence[slot] =
            evaluateMixedSpeciesMechanicalCompetence(opticalLookup, primaryKey, secondaryKey, secondaryByte);
    }

    std::array<glm::vec3, surfaceStratigraphyLayerCount> modulatedBands{};
    const float skinFloat = static_cast<float>(skinKelvin);
    for (std::size_t slot = 0U; slot < surfaceStratigraphyLayerCount; ++slot) {
        modulatedBands[slot] =
            modulateStratumMatteAlbedoRgb(result.stratigraphy.layerMatteAlbedosRgb[slot], damage, skinFloat);
    }
    result.topMatteAlbedoRgb = evaluateStratigraphicAlbedoAtExhumationDepth(
        result.stratigraphy.upperLayerThicknessesMeters, modulatedBands, 0.0);
    return result;
}

} // namespace derivean::engine::surfaceExplorer
