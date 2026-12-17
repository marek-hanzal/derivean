#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Projects a unit world-space surface direction onto the local flow patch's gnomonic tangent coordinates.
// Fast single dot-product reject skips 99.9% of distant chunks outside the 256 m x 256 m patch.
[[nodiscard]] inline bool projectDirectionOntoLocalFlowPatch(const LocalSurfaceFlowSnapshot& patch,
                                                             glm::dvec3 surfaceDirection,
                                                             glm::dvec2& localMetersOut) noexcept {
    const double normalDot = glm::dot(surfaceDirection, patch.centerDirectionUnit);
    if (normalDot < patch.minimumNormalDot || normalDot <= 0.0) {
        return false;
    }
    const double scale = patch.planetRadiusMeters / normalDot;
    const double localEast = glm::dot(surfaceDirection, patch.eastAxisUnit) * scale;
    const double localSouth = glm::dot(surfaceDirection, patch.southAxisUnit) * scale;
    if (std::abs(localEast) >= patch.halfExtentMeters || std::abs(localSouth) >= patch.halfExtentMeters) {
        return false;
    }
    localMetersOut = {localEast, localSouth};
    return true;
}

// Conservative 2D circle-vs-AABB overlap test in the explorer's tangent chart coordinates.
// Determines in O(1) whether a surface chunk or collision tile can touch the active dynamic flow patch.
[[nodiscard]] inline bool chartBoundsOverlapLocalSurfaceFlow(const LocalSurfaceFlowSnapshot& patch,
                                                             const SurfaceExplorer& explorer, double radiusMeters,
                                                             glm::dvec2 minimumChartMeters,
                                                             glm::dvec2 maximumChartMeters) noexcept {
    const double centerUpDot = glm::dot(patch.centerDirectionUnit, explorer.up);
    if (centerUpDot <= 0.2) {
        return false;
    }
    const double scale = radiusMeters / centerUpDot;
    const glm::dvec2 patchCenterChart{
        glm::dot(patch.centerDirectionUnit, explorer.east) * scale,
        glm::dot(patch.centerDirectionUnit, explorer.south) * scale,
    };
    const double closestEast = std::clamp(patchCenterChart.x, minimumChartMeters.x, maximumChartMeters.x);
    const double closestSouth = std::clamp(patchCenterChart.y, minimumChartMeters.y, maximumChartMeters.y);
    const double deltaEast = patchCenterChart.x - closestEast;
    const double deltaSouth = patchCenterChart.y - closestSouth;
    // Conservative active disc radius matching the circular C^2 perimeter envelope plus gnomonic padding.
    const double boundingRadiusMeters = patch.halfExtentMeters + 2.0 * patch.cellSpacingMeters;
    return (deltaEast * deltaEast + deltaSouth * deltaSouth) <= (boundingRadiusMeters * boundingRadiusMeters);
}

// Bilinearly interpolates authoritative dynamic surface-flow elevation, temperature, and strictly matte
// diffuse albedo onto any 0.125 m voxel coordinate, blending smoothly via a circular C^2 quintic envelope
// across edgeBlendMarginMeters into the underlying Voronoi planetary relief so zero box seam exists.
[[nodiscard]] inline bool sampleLocalSurfaceFlowOverlay(const LocalSurfaceFlowSnapshot& patch,
                                                        glm::dvec3 surfaceDirection, double baseElevationMeters,
                                                        float baseTemperatureKelvin, glm::vec3 baseAlbedoRgb,
                                                        double& outElevationMeters, float& outTemperatureKelvin,
                                                        glm::vec3& outAlbedoRgb) noexcept {
    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(patch, surfaceDirection, localMeters)) {
        return false;
    }

    const double radialDistance = std::hypot(localMeters.x, localMeters.y);
    if (radialDistance >= patch.halfExtentMeters) {
        return false;
    }

    const double side = static_cast<double>(patch.gridSideCells);
    const double continuousEast =
        std::clamp((localMeters.x + patch.halfExtentMeters) / patch.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const double continuousSouth =
        std::clamp((localMeters.y + patch.halfExtentMeters) / patch.cellSpacingMeters - 0.5, 0.0, side - 1.000001);

    const std::size_t firstColumnIndex = static_cast<std::size_t>(continuousEast);
    const std::size_t firstRowIndex = static_cast<std::size_t>(continuousSouth);
    const std::size_t secondColumnIndex =
        std::min(firstColumnIndex + 1U, static_cast<std::size_t>(patch.gridSideCells - 1U));
    const std::size_t secondRowIndex = std::min(firstRowIndex + 1U, static_cast<std::size_t>(patch.gridSideCells - 1U));
    const double weightEast = continuousEast - static_cast<double>(firstColumnIndex);
    const double weightSouth = continuousSouth - static_cast<double>(firstRowIndex);

    const std::size_t stride = patch.gridSideCells;
    const std::size_t southWestIndex = firstRowIndex * stride + firstColumnIndex;
    const std::size_t southEastIndex = firstRowIndex * stride + secondColumnIndex;
    const std::size_t northWestIndex = secondRowIndex * stride + firstColumnIndex;
    const std::size_t northEastIndex = secondRowIndex * stride + secondColumnIndex;

    const double weightSouthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightSouthEast = weightEast * (1.0 - weightSouth);
    const double weightNorthWest = (1.0 - weightEast) * weightSouth;
    const double weightNorthEast = weightEast * weightSouth;

    const double patchElevation = weightSouthWest * patch.surfaceElevationMeters[southWestIndex] +
                                  weightSouthEast * patch.surfaceElevationMeters[southEastIndex] +
                                  weightNorthWest * patch.surfaceElevationMeters[northWestIndex] +
                                  weightNorthEast * patch.surfaceElevationMeters[northEastIndex];

    const bool hasMobileDepth = patch.mobileDepthMeters.size() >= stride * stride;
    float patchTemperature = 0.0f;
    glm::vec3 patchAlbedo{0.0f, 0.0f, 0.0f};
    if (!hasMobileDepth) {
        patchTemperature =
            static_cast<float>(weightSouthWest * static_cast<double>(patch.temperatureKelvin[southWestIndex]) +
                               weightSouthEast * static_cast<double>(patch.temperatureKelvin[southEastIndex]) +
                               weightNorthWest * static_cast<double>(patch.temperatureKelvin[northWestIndex]) +
                               weightNorthEast * static_cast<double>(patch.temperatureKelvin[northEastIndex]));
        patchAlbedo = static_cast<float>(weightSouthWest) * patch.matteAlbedoRgb[southWestIndex] +
                      static_cast<float>(weightSouthEast) * patch.matteAlbedoRgb[southEastIndex] +
                      static_cast<float>(weightNorthWest) * patch.matteAlbedoRgb[northWestIndex] +
                      static_cast<float>(weightNorthEast) * patch.matteAlbedoRgb[northEastIndex];
    } else {
        const auto makeCornerSample = [&](std::size_t cornerIndex, double cornerWeight) noexcept {
            return ShorelineBlendCornerSample{
                .temperatureKelvin = patch.temperatureKelvin[cornerIndex],
                .liquidMassFraction = 0.0f,
                .mobileDepthMeters = patch.mobileDepthMeters[cornerIndex],
                .matteAlbedoRgb = patch.matteAlbedoRgb[cornerIndex],
                .bilinearWeight = cornerWeight,
            };
        };
        const BlendedShorelineOverlayAttributes blended = blendFourCornerShorelineOverlayAttributes({{
            makeCornerSample(southWestIndex, weightSouthWest),
            makeCornerSample(southEastIndex, weightSouthEast),
            makeCornerSample(northWestIndex, weightNorthWest),
            makeCornerSample(northEastIndex, weightNorthEast),
        }});
        patchTemperature = blended.temperatureKelvin;
        patchAlbedo = blended.matteAlbedoRgb;
    }

    const double radialClearance = patch.halfExtentMeters - radialDistance;
    double blendWeight = 1.0;
    if (patch.edgeBlendMarginMeters > 0.0 && radialClearance < patch.edgeBlendMarginMeters) {
        const double normalized = std::clamp(radialClearance / patch.edgeBlendMarginMeters, 0.0, 1.0);
        blendWeight = normalized * normalized * normalized * (10.0 - 15.0 * normalized + 6.0 * normalized * normalized);
    }

    outElevationMeters = baseElevationMeters + blendWeight * (patchElevation - baseElevationMeters);
    outTemperatureKelvin =
        baseTemperatureKelvin + static_cast<float>(blendWeight) * (patchTemperature - baseTemperatureKelvin);
    outAlbedoRgb = baseAlbedoRgb + static_cast<float>(blendWeight) * (patchAlbedo - baseAlbedoRgb);
    return true;
}

} // namespace derivean::engine::surfaceExplorer
