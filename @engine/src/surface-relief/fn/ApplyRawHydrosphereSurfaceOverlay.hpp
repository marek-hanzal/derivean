#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/InterpolateOceanWindWaveDecomposition.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {
namespace detail {

[[nodiscard]] inline double evaluateRawHydrosphereSmoothRamp(double value, double edgeStart, double edgeEnd) noexcept {
    if (!std::isfinite(value)) {
        return 0.0;
    }
    const double span = edgeEnd - edgeStart;
    if (!(span > 0.0)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace detail

// Evaluates pure raw SCVT hydrosphere state across a Delaunay triangle: equipotential wet-basin water surface,
// water depth, raw JONSWAP wind-wave parameters, and pure Archimedes sea-ice freeboard (Feistel & Wagner 2006)
// with zero procedural Voronoi floe noise or regional ponded lake synthesis.
inline void applyRawHydrosphereSurfaceOverlay(const SurfaceHydrosphereReliefFields& hydrosphere,
                                              const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                              const std::array<double, 3U>& barycentricWeights,
                                              double surfaceTemperatureKelvin, double& elevationMetersInOut,
                                              glm::vec3* matteAlbedoRgbInOut = nullptr,
                                              OceanAndSeaIceSurfaceDecomposition* decompositionOut = nullptr,
                                              SurfaceOpticalProperties* opticalPropertiesInOut = nullptr) noexcept {
    if (decompositionOut != nullptr) {
        *decompositionOut = OceanAndSeaIceSurfaceDecomposition{
            .solidBedElevationMeters = elevationMetersInOut,
            .dryBedAlbedoRgb = matteAlbedoRgbInOut != nullptr ? *matteAlbedoRgbInOut : glm::vec3{0.0f},
        };
    }
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (cellCount == 0U || hydrosphere.cellWaterSurfaceElevationMeters.size() != cellCount ||
        vertexCellIndices[0U] >= cellCount || vertexCellIndices[1U] >= cellCount ||
        vertexCellIndices[2U] >= cellCount) {
        return;
    }

    const bool hasIceData = hydrosphere.cellSurfaceIceFraction.size() == cellCount &&
                            hydrosphere.cellSeaIceThicknessMeters.size() == cellCount;
    const detail::ResolvedHydrosphereWetBasin wetBasin =
        detail::resolveHydrosphereWetBasin(hydrosphere, vertexCellIndices, barycentricWeights, hasIceData);
    if (!wetBasin.valid) {
        return;
    }

    const double localWaterSurfaceElevationMeters = wetBasin.localWaterSurfaceElevationMeters;
    const double rawWaterDepthMeters = localWaterSurfaceElevationMeters - elevationMetersInOut;
    if (decompositionOut != nullptr) {
        decompositionOut->waterSurfaceReferenceElevationMeters = localWaterSurfaceElevationMeters;
        decompositionOut->hasNearbyWaterSurface = true;
    }
    if (!(rawWaterDepthMeters > 0.0)) {
        return;
    }

    const double wetWeightSum = wetBasin.wetWeightSum;
    const double wetDomainWeight = wetBasin.wetDomainWeight;
    const double effectiveWaterDepthMeters = rawWaterDepthMeters * wetDomainWeight;
    const double localIceFraction = std::clamp(wetBasin.wetCornerIceFraction * wetDomainWeight, 0.0, 1.0);
    const double liquidShoreFactor = 1.0 - detail::evaluateRawHydrosphereSmoothRamp(localIceFraction, 0.65, 0.90);
    const double seabedWetnessFraction =
        wetDomainWeight *
        std::max(liquidShoreFactor, detail::evaluateRawHydrosphereSmoothRamp(effectiveWaterDepthMeters, 0.0, 0.05));

    const double solidBedElevationMeters = elevationMetersInOut;
    elevationMetersInOut = solidBedElevationMeters + effectiveWaterDepthMeters;

    if (decompositionOut != nullptr) {
        decompositionOut->solidBedElevationMeters = solidBedElevationMeters;
        decompositionOut->effectiveWaterDepthMeters = effectiveWaterDepthMeters;
        decompositionOut->planetaryWaterDepthMeters = effectiveWaterDepthMeters;
        decompositionOut->waterSurfaceReferenceElevationMeters = solidBedElevationMeters + effectiveWaterDepthMeters;
        decompositionOut->seabedWetnessFraction = static_cast<float>(seabedWetnessFraction);
        decompositionOut->hasWater = true;
        populateOceanWindWaveDecomposition(hydrosphere, vertexCellIndices, wetBasin.activeBasinWeights, wetWeightSum,
                                           wetDomainWeight, *decompositionOut);
    }

    glm::vec3 waterAlbedoRgb{0.0f};
    if (matteAlbedoRgbInOut != nullptr) {
        waterAlbedoRgb =
            evaluatePopeFryWaterAlbedoRgb(*matteAlbedoRgbInOut, effectiveWaterDepthMeters, seabedWetnessFraction);
        *matteAlbedoRgbInOut = waterAlbedoRgb;
    }

    if (!hasIceData || !(localIceFraction > 1.0e-4)) {
        return;
    }

    // Pure Archimedes sea-ice buoyancy freeboard and draft directly from SCVT column ice mass and fraction.
    const double maximumFloatingThicknessMeters =
        effectiveWaterDepthMeters / simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
    const double inFloeIceThicknessMeters = std::min(
        wetBasin.cellAverageIceThicknessMeters / std::max(wetBasin.wetCornerIceFraction, 0.05),
        maximumFloatingThicknessMeters);
    const double shorelineIceTaper = detail::evaluateRawHydrosphereSmoothRamp(effectiveWaterDepthMeters, 0.05, 0.60);
    const double iceMarginTaper = detail::evaluateRawHydrosphereSmoothRamp(localIceFraction, 1.0e-4, 0.08);
    const double combinedIceTaper = shorelineIceTaper * iceMarginTaper;
    const double effectiveSeaIceCover = std::clamp(localIceFraction * combinedIceTaper, 0.0, 1.0);
    const double freeboardDeltaMeters =
        std::min(inFloeIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio, 2.5) *
        effectiveSeaIceCover;
    const double iceDraftMeters =
        std::min(inFloeIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceDraftRatio *
                     effectiveSeaIceCover,
                 effectiveWaterDepthMeters);

    elevationMetersInOut += freeboardDeltaMeters;

    if (decompositionOut != nullptr) {
        decompositionOut->seaIceFreeboardDeltaMeters = freeboardDeltaMeters;
        decompositionOut->seaIceDraftMeters = iceDraftMeters;
        decompositionOut->seaIceBlendWeight = static_cast<float>(effectiveSeaIceCover);
        decompositionOut->seaIceConcentrationFraction = static_cast<float>(localIceFraction);
        decompositionOut->seaIceThicknessMeters = static_cast<float>(inFloeIceThicknessMeters);
    }
    if (matteAlbedoRgbInOut != nullptr) {
        const glm::vec3 seaIceTopAlbedoRgb = evaluateSeaIceTopAlbedoRgb(surfaceTemperatureKelvin);
        *matteAlbedoRgbInOut = glm::mix(waterAlbedoRgb, seaIceTopAlbedoRgb, static_cast<float>(effectiveSeaIceCover));
        if (decompositionOut != nullptr) {
            decompositionOut->seaIceSurfaceAlbedoRgb = seaIceTopAlbedoRgb;
        }
    }
    if (opticalPropertiesInOut != nullptr) {
        applySeaIceSurfaceOpticalProperties(*opticalPropertiesInOut, static_cast<float>(effectiveSeaIceCover),
                                            surfaceTemperatureKelvin);
    }
}

} // namespace derivean::engine::surfaceExplorer
