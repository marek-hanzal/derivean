#pragma once

#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Computes the conservative top scissor height [0..targetHeight] for the half-resolution atmospheric shell +
// volumetric cloud pass: rows strictly below the solid-planet occluder sphere horizon are guaranteed covered by Pass 1
// opaque terrain, allowing Apple Silicon TBDR to skip volumetric cloud raymarching on occluded ocean/ground pixels.
[[nodiscard]] inline std::uint32_t computeSkyAtmosphereHorizonScissorHeightPixels(
    const PlanetSurfaceSkyUniforms& skyUniforms, std::uint32_t targetHeightPixels,
    bool hasOpaquePlanetSurface) noexcept {
    if (!hasOpaquePlanetSurface || targetHeightPixels == 0U) {
        return targetHeightPixels;
    }
    const glm::dvec3 observerPositionMeters{skyUniforms.observerPositionMeters.x, skyUniforms.observerPositionMeters.y,
                                            skyUniforms.observerPositionMeters.z};
    const double observerRadiusMeters = glm::length(observerPositionMeters);
    const double occluderRadiusMeters = static_cast<double>(skyUniforms.observerPositionMeters.w);
    const double planetRadiusMeters = static_cast<double>(skyUniforms.atmosphericShellParameters.z);
    if (!(observerRadiusMeters > occluderRadiusMeters) || !(occluderRadiusMeters > 1.0) ||
        !(planetRadiusMeters > 1.0)) {
        return targetHeightPixels;
    }
    const double cosineHorizonDip = std::clamp(occluderRadiusMeters / observerRadiusMeters, -1.0, 1.0);
    const double horizonArcMeters = std::acos(cosineHorizonDip) * planetRadiusMeters;
    const double maximumChartArcMeters =
        planetRadiusMeters *
        std::atan(static_cast<double>(engine::surfaceExplorer::outerSurfaceChartExtentMeters) / planetRadiusMeters);
    if (horizonArcMeters >= 0.70 * maximumChartArcMeters) {
        return targetHeightPixels;
    }
    const glm::dvec3 observerUpUnit = observerPositionMeters / observerRadiusMeters;
    const glm::dvec3 worldLook{skyUniforms.worldLookAndExposure.x, skyUniforms.worldLookAndExposure.y,
                               skyUniforms.worldLookAndExposure.z};
    const glm::dvec3 worldRight{skyUniforms.worldRight.x, skyUniforms.worldRight.y, skyUniforms.worldRight.z};
    const glm::dvec3 worldUp{skyUniforms.worldUp.x, skyUniforms.worldUp.y, skyUniforms.worldUp.z};
    if (glm::dot(worldUp, observerUpUnit) <= 0.1) {
        return targetHeightPixels;
    }

    const double sineHorizonDip = std::sqrt(std::max(0.0, 1.0 - cosineHorizonDip * cosineHorizonDip));
    const double occluderSineThreshold = -sineHorizonDip;
    const auto isRayAboveSolidPlanetHorizon = [&](double normalizedDeviceX, double normalizedDeviceY) noexcept -> bool {
        const glm::dvec3 ray = worldLook + worldRight * normalizedDeviceX + worldUp * normalizedDeviceY;
        const double rayLength = glm::length(ray);
        return !(rayLength > 1.0e-12) || (glm::dot(ray, observerUpUnit) >= occluderSineThreshold * rayLength);
    };

    double lowestSkyNormalizedDeviceY = 2.0;
    constexpr int horizontalProbeCount = 17;
    for (int probeIndex = 0; probeIndex < horizontalProbeCount; ++probeIndex) {
        const double normalizedDeviceX =
            -1.0 + 2.0 * (static_cast<double>(probeIndex) / static_cast<double>(horizontalProbeCount - 1));
        if (isRayAboveSolidPlanetHorizon(normalizedDeviceX, -1.0)) {
            return targetHeightPixels;
        }
        if (!isRayAboveSolidPlanetHorizon(normalizedDeviceX, 1.0)) {
            continue;
        }
        double lowerNormalizedDeviceY = -1.0;
        double upperNormalizedDeviceY = 1.0;
        for (int iteration = 0; iteration < 16; ++iteration) {
            const double midpointNormalizedDeviceY = 0.5 * (lowerNormalizedDeviceY + upperNormalizedDeviceY);
            if (isRayAboveSolidPlanetHorizon(normalizedDeviceX, midpointNormalizedDeviceY)) {
                upperNormalizedDeviceY = midpointNormalizedDeviceY;
            } else {
                lowerNormalizedDeviceY = midpointNormalizedDeviceY;
            }
        }
        lowestSkyNormalizedDeviceY = std::min(lowestSkyNormalizedDeviceY, lowerNormalizedDeviceY);
    }
    if (lowestSkyNormalizedDeviceY > 1.0) {
        return 0U;
    }
    constexpr double bilinearSafetyMarginTexels = 8.0;
    const double visibleBottomRow =
        std::ceil((0.5 - 0.5 * lowestSkyNormalizedDeviceY) * static_cast<double>(targetHeightPixels)) +
        bilinearSafetyMarginTexels;
    return static_cast<std::uint32_t>(std::clamp(visibleBottomRow, 1.0, static_cast<double>(targetHeightPixels)));
}

} // namespace derivean::render::world
