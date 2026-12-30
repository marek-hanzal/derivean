#pragma once

#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

struct ResolvedHydrosphereWetBasin {
    bool valid = false;
    double wetWeightSum = 0.0;
    double localWaterSurfaceElevationMeters = 0.0;
    double wetCornerIceFraction = 0.0;
    double cellAverageIceThicknessMeters = 0.0;
    double wetDomainWeight = 0.0;
    std::array<double, 3U> activeBasinWeights{};
};

// Resolves the dominant connected wet basin on a Delaunay triangle without tilting water across disconnected basins
// (|H_i - H_j| > 1.0 m) or smoothly ramping ocean water down across 30 km of a dry sub-sea-level depression.
[[nodiscard]] inline ResolvedHydrosphereWetBasin resolveHydrosphereWetBasin(
    const SurfaceHydrosphereReliefFields& hydrosphere, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, bool hasIceData) noexcept {
    constexpr double maximumConnectedBasinHeadDifferenceMeters = 1.0;
    ResolvedHydrosphereWetBasin resolved{};

    std::size_t dominantWetCorner = 3U;
    double dominantWetWeight = -1.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        const double weight = std::max(0.0, barycentricWeights[corner]);
        if (hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f &&
            (dominantWetCorner >= 3U || weight > dominantWetWeight ||
             (weight == dominantWetWeight && cellIndex < vertexCellIndices[dominantWetCorner]))) {
            dominantWetCorner = corner;
            dominantWetWeight = weight;
        }
    }
    if (dominantWetCorner >= 3U) {
        return resolved;
    }

    const double dominantSurfaceElevationMeters =
        hydrosphere.cellWaterSurfaceElevationMeters[vertexCellIndices[dominantWetCorner]];
    double wetWeightSum = 0.0;
    double weightedWaterSurfaceElevation = 0.0;
    double weightedIceFraction = 0.0;
    double weightedIceThickness = 0.0;
    std::array<double, 3U> activeBasinWeights = barycentricWeights;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (!(hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f)) {
            continue;
        }
        const double cornerSurfaceElevation = hydrosphere.cellWaterSurfaceElevationMeters[cellIndex];
        if (std::abs(cornerSurfaceElevation - dominantSurfaceElevationMeters) >
            maximumConnectedBasinHeadDifferenceMeters) {
            activeBasinWeights[corner] = 0.0;
            continue;
        }
        const double weight = std::max(0.0, barycentricWeights[corner]);
        wetWeightSum += weight;
        weightedWaterSurfaceElevation += weight * cornerSurfaceElevation;
        if (hasIceData) {
            weightedIceFraction += weight * static_cast<double>(hydrosphere.cellSurfaceIceFraction[cellIndex]);
            weightedIceThickness += weight * static_cast<double>(hydrosphere.cellSeaIceThicknessMeters[cellIndex]);
        }
    }
    if (!(wetWeightSum > 1.0e-9)) {
        return resolved;
    }

    const double localWaterSurfaceElevationMeters = weightedWaterSurfaceElevation / wetWeightSum;
    double dryBelowWaterWeight = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f) {
            continue;
        }
        const double submergenceMeters =
            localWaterSurfaceElevationMeters - hydrosphere.cellWaterSurfaceElevationMeters[cellIndex];
        if (submergenceMeters > 0.0) {
            dryBelowWaterWeight +=
                std::max(0.0, barycentricWeights[corner]) * magmaCrustSmoothRamp(submergenceMeters, 0.0, 1.0);
        }
    }
    if (dryBelowWaterWeight >= 0.5 || dryBelowWaterWeight >= wetWeightSum) {
        return resolved;
    }
    const double wetDomainWeight = magmaCrustSmoothRamp(wetWeightSum, 0.0, 0.02);
    if (!(wetDomainWeight > 0.0)) {
        return resolved;
    }

    resolved.valid = true;
    resolved.wetWeightSum = wetWeightSum;
    resolved.localWaterSurfaceElevationMeters = localWaterSurfaceElevationMeters;
    resolved.wetCornerIceFraction = hasIceData ? std::clamp(weightedIceFraction / wetWeightSum, 0.0, 1.0) : 0.0;
    resolved.cellAverageIceThicknessMeters = hasIceData ? std::max(0.0, weightedIceThickness / wetWeightSum) : 0.0;
    resolved.wetDomainWeight = wetDomainWeight;
    resolved.activeBasinWeights = activeBasinWeights;
    return resolved;
}

struct PreparedHydrosphereWetBasinOverlay {
    ResolvedHydrosphereWetBasin wetBasin{};
    bool hasIceData = false;
};

// Shared overlay preamble initializing optional decomposition output, validating cell indices, and resolving the
// dominant connected wet basin once across raw SCVT hydrosphere and Voronoi sea-ice floe evaluators.
[[nodiscard]] inline PreparedHydrosphereWetBasinOverlay prepareHydrosphereWetBasinOverlay(
    const SurfaceHydrosphereReliefFields& hydrosphere, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, double solidBedElevationMeters, const glm::vec3* matteAlbedoRgb,
    OceanAndSeaIceSurfaceDecomposition* decompositionOut) noexcept {
    if (decompositionOut != nullptr) {
        *decompositionOut = OceanAndSeaIceSurfaceDecomposition{
            .solidBedElevationMeters = solidBedElevationMeters,
            .dryBedAlbedoRgb = matteAlbedoRgb != nullptr ? *matteAlbedoRgb : glm::vec3{0.0f},
        };
    }
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (cellCount == 0U || hydrosphere.cellWaterSurfaceElevationMeters.size() != cellCount ||
        vertexCellIndices[0U] >= cellCount || vertexCellIndices[1U] >= cellCount ||
        vertexCellIndices[2U] >= cellCount) {
        return {};
    }
    const bool hasIceData = hydrosphere.cellSurfaceIceFraction.size() == cellCount &&
                            hydrosphere.cellSeaIceThicknessMeters.size() == cellCount;
    return PreparedHydrosphereWetBasinOverlay{
        .wetBasin = resolveHydrosphereWetBasin(hydrosphere, vertexCellIndices, barycentricWeights, hasIceData),
        .hasIceData = hasIceData,
    };
}

} // namespace derivean::engine::surfaceExplorer::detail
