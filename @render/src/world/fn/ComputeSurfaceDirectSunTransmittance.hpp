#pragma once

#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

namespace detail {

[[nodiscard]] inline double smoothSolarStep(double edgeZero, double edgeOne, double value) noexcept {
    if (edgeOne <= edgeZero) {
        return value >= edgeOne ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeZero) / (edgeOne - edgeZero), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] inline glm::dvec3 integrateSurfaceAtmosphericHalfColumnTriple(
    double impactDistanceSquared, double startMeters, double endMeters, double planetRadiusMeters,
    double inverseRayleighScaleHeight, double inverseMieScaleHeight, double inverseFogScaleHeight,
    bool includeMieColumn, bool includeFogColumn) noexcept {
    constexpr int sampleCount = 6;
    const double intervalMeters = endMeters - startMeters;
    double rayleighColumn = 0.0;
    double mieColumn = 0.0;
    double fogColumn = 0.0;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const double fractionAtStart = static_cast<double>(sampleIndex) / static_cast<double>(sampleCount);
        const double fractionAtEnd = static_cast<double>(sampleIndex + 1) / static_cast<double>(sampleCount);
        const double leftMeters = startMeters + intervalMeters * fractionAtStart * fractionAtStart;
        const double rightMeters = startMeters + intervalMeters * fractionAtEnd * fractionAtEnd;
        const double sampleDistanceMeters = 0.5 * (leftMeters + rightMeters);
        const double stepWidthMeters = rightMeters - leftMeters;
        const double altitudeMeters = std::max(
            0.0, std::sqrt(impactDistanceSquared + sampleDistanceMeters * sampleDistanceMeters) - planetRadiusMeters);
        rayleighColumn += stepWidthMeters * std::exp(-altitudeMeters * inverseRayleighScaleHeight);
        if (includeMieColumn) {
            mieColumn += stepWidthMeters * std::exp(-altitudeMeters * inverseMieScaleHeight);
        }
        if (includeFogColumn) {
            fogColumn += stepWidthMeters * std::exp(-altitudeMeters * inverseFogScaleHeight);
        }
    }
    return {rayleighColumn * inverseRayleighScaleHeight, mieColumn * inverseMieScaleHeight,
            fogColumn * inverseFogScaleHeight};
}

} // namespace detail

// Evaluates three-scale-height Beer-Lambert spectral direct solar transmittance RGB (Rayleigh, upper Mie/absorption,
// and boundary-layer volumetric ground fog) matching SkyAtmosphericShell.slang:atmosphericShellSunTransmittance
// (returns exact {1,1,1,0} in vacuum or when daylight is disabled).
// References: Bruneton & Neyret (2008); Hillaire (2020) (docs/credits.md).
[[nodiscard]] inline glm::vec4 computeSurfaceDirectSunTransmittanceRgb(
    const glm::dvec3& surfacePositionMeters, const glm::dvec3& sunDirectionUnit, double planetRadiusMeters,
    double densityScaleHeightMeters, float surfacePressureScale, double solarAngularRadiusRadians,
    const AtmosphericOpticalUniforms& optics) noexcept {
    if (!(surfacePressureScale > 0.0f) || !(planetRadiusMeters > 0.0) || !std::isfinite(planetRadiusMeters) ||
        !std::isfinite(densityScaleHeightMeters) || !std::isfinite(surfacePressureScale) ||
        !std::isfinite(solarAngularRadiusRadians) || !std::isfinite(surfacePositionMeters.x) ||
        !std::isfinite(surfacePositionMeters.y) || !std::isfinite(surfacePositionMeters.z) ||
        !std::isfinite(sunDirectionUnit.x) || !std::isfinite(sunDirectionUnit.y) ||
        !std::isfinite(sunDirectionUnit.z)) {
        return {1.0f, 1.0f, 1.0f, 0.0f};
    }

    const double sunDirectionLength = glm::length(sunDirectionUnit);
    const double sampleRadiusSquared = glm::dot(surfacePositionMeters, surfacePositionMeters);
    if (!(sunDirectionLength > 1.0e-12) || !(sampleRadiusSquared > 1.0)) {
        return {1.0f, 1.0f, 1.0f, 0.0f};
    }
    const glm::dvec3 normalizedSunDirection = sunDirectionUnit / sunDirectionLength;

    const glm::dvec3 physicalRayleigh =
        glm::max(glm::dvec3(optics.rayleighOpticalDepthAndMieAsymmetry), glm::dvec3{0.0});
    const glm::dvec3 physicalMieAndAbsorption =
        glm::max(glm::dvec3(optics.mieOpticalDepthAndMultiScatterWeight), glm::dvec3{0.0}) +
        glm::max(glm::dvec3(optics.absorptionOpticalDepthAndSkyIrradianceBoost), glm::dvec3{0.0});
    const double groundFogExtinctionPerMeter =
        std::max(0.0, static_cast<double>(optics.lowerBoundaryThermalRadianceAndFogExtinction.w));
    const double groundFogScaleHeightMeters =
        std::max(250.0, static_cast<double>(optics.groundFogAlbedoAndScaleHeightMeters.w));
    const double groundFogVerticalOpticalDepth = groundFogExtinctionPerMeter * groundFogScaleHeightMeters;
    const bool includeMieColumn =
        std::max({physicalMieAndAbsorption.x, physicalMieAndAbsorption.y, physicalMieAndAbsorption.z}) > 1.0e-7;
    const bool includeFogColumn = groundFogVerticalOpticalDepth > 1.0e-7;
    if (std::max({physicalRayleigh.x, physicalRayleigh.y, physicalRayleigh.z}) <= 1.0e-7 && !includeMieColumn &&
        !includeFogColumn) {
        return {1.0f, 1.0f, 1.0f, 0.0f};
    }

    constexpr double atmosphereTopInScaleHeights = 12.0;
    const double multiScatterWeight =
        std::clamp(static_cast<double>(optics.mieOpticalDepthAndMultiScatterWeight.w), 0.0, 1.0);
    const double mieScaleHeightRatio = std::clamp(0.18 + (0.55 - 0.18) * multiScatterWeight, 0.05, 1.0);
    const double safeScaleHeightMeters = std::max(densityScaleHeightMeters, 1.0);
    const double atmosphereRadiusMeters = planetRadiusMeters + atmosphereTopInScaleHeights * safeScaleHeightMeters;

    const double sampleRadiusMeters = std::sqrt(sampleRadiusSquared);
    const double solarZenithCosine =
        std::clamp(glm::dot(surfacePositionMeters, normalizedSunDirection) / sampleRadiusMeters, -1.0, 1.0);
    const double radiusRatio = planetRadiusMeters / sampleRadiusMeters;
    const double horizonZenithCosine = -std::sqrt(std::max(0.0, 1.0 - radiusRatio * radiusRatio));
    const double transitionHalfWidth = radiusRatio * std::max(0.0, solarAngularRadiusRadians);
    const double visibleSolarFraction = detail::smoothSolarStep(
        horizonZenithCosine - transitionHalfWidth, horizonZenithCosine + transitionHalfWidth, solarZenithCosine);
    if (visibleSolarFraction <= 0.0) {
        return {0.0f, 0.0f, 0.0f, 0.0f};
    }

    const double surfaceAltitudeMeters = std::max(0.0, sampleRadiusMeters - planetRadiusMeters);
    const double inverseRayleighScaleHeight = 1.0 / safeScaleHeightMeters;
    const double inverseMieScaleHeight = inverseRayleighScaleHeight / mieScaleHeightRatio;
    const double inverseFogScaleHeight = 1.0 / groundFogScaleHeightMeters;
    const double rayleighDensity = std::exp(-surfaceAltitudeMeters * inverseRayleighScaleHeight);
    const double mieDensity = includeMieColumn ? std::exp(-surfaceAltitudeMeters * inverseMieScaleHeight) : 0.0;
    const double fogDensity = includeFogColumn ? std::exp(-surfaceAltitudeMeters * inverseFogScaleHeight) : 0.0;

    const double solarProjectionMeters = std::max(solarZenithCosine, horizonZenithCosine) * sampleRadiusMeters;
    const double solarProjectionSquared = solarProjectionMeters * solarProjectionMeters;
    const double impactDistanceSquared = std::max(0.0, sampleRadiusSquared - solarProjectionSquared);
    const double exitDiscriminant =
        (atmosphereRadiusMeters * atmosphereRadiusMeters - sampleRadiusSquared) + solarProjectionSquared;
    const double exitMeters = std::sqrt(std::max(0.0, exitDiscriminant));

    double steepRayWeight = 0.0;
    glm::dvec3 steepColumns{0.0, 0.0, 0.0};
    if (solarProjectionMeters > 0.0 && exitMeters > solarProjectionMeters) {
        const double cosineAtStart = solarProjectionMeters / sampleRadiusMeters;
        const double cosineAtExit = exitMeters / atmosphereRadiusMeters;
        const double relativeCosineChange = 1.0 - cosineAtStart / std::max(cosineAtExit, cosineAtStart);
        steepRayWeight = 1.0 - detail::smoothSolarStep(0.01, 0.02, relativeCosineChange);
        if (steepRayWeight > 0.0) {
            const double secantMean = 0.5 * (1.0 / cosineAtStart + 1.0 / cosineAtExit);
            const double verticalRayleighColumn =
                std::max(0.0, rayleighDensity - std::exp(-atmosphereTopInScaleHeights));
            const double verticalMieColumn =
                includeMieColumn
                    ? std::max(0.0, mieDensity - std::exp(-atmosphereTopInScaleHeights / mieScaleHeightRatio))
                    : 0.0;
            const double verticalFogColumn =
                includeFogColumn ? std::max(0.0, fogDensity - std::exp(-atmosphereTopInScaleHeights *
                                                                       safeScaleHeightMeters * inverseFogScaleHeight))
                                 : 0.0;
            steepColumns = {verticalRayleighColumn * secantMean, verticalMieColumn * secantMean,
                            verticalFogColumn * secantMean};
            if (steepRayWeight >= 1.0) {
                const glm::dvec3 opticalDepth = physicalRayleigh * steepColumns.x +
                                                physicalMieAndAbsorption * steepColumns.y +
                                                glm::dvec3{groundFogVerticalOpticalDepth * steepColumns.z};
                return {static_cast<float>(visibleSolarFraction * std::exp(-opticalDepth.x)),
                        static_cast<float>(visibleSolarFraction * std::exp(-opticalDepth.y)),
                        static_cast<float>(visibleSolarFraction * std::exp(-opticalDepth.z)), 0.0f};
            }
        }
    }

    glm::dvec3 normalizedColumns = detail::integrateSurfaceAtmosphericHalfColumnTriple(
        impactDistanceSquared, std::max(0.0, solarProjectionMeters), std::max(solarProjectionMeters, exitMeters),
        planetRadiusMeters, inverseRayleighScaleHeight, inverseMieScaleHeight, inverseFogScaleHeight, includeMieColumn,
        includeFogColumn);
    if (solarProjectionMeters < 0.0) {
        normalizedColumns += detail::integrateSurfaceAtmosphericHalfColumnTriple(
            impactDistanceSquared, 0.0, -solarProjectionMeters, planetRadiusMeters, inverseRayleighScaleHeight,
            inverseMieScaleHeight, inverseFogScaleHeight, includeMieColumn, includeFogColumn);
    }
    const glm::dvec3 finalColumns = normalizedColumns + (steepColumns - normalizedColumns) * steepRayWeight;
    const glm::dvec3 opticalDepth = physicalRayleigh * finalColumns.x + physicalMieAndAbsorption * finalColumns.y +
                                    glm::dvec3{groundFogVerticalOpticalDepth * finalColumns.z};
    return {static_cast<float>(visibleSolarFraction * std::exp(-opticalDepth.x)),
            static_cast<float>(visibleSolarFraction * std::exp(-opticalDepth.y)),
            static_cast<float>(visibleSolarFraction * std::exp(-opticalDepth.z)), 0.0f};
}

} // namespace derivean::render::world
