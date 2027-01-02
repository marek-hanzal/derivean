#pragma once

#include "world/fn/SpectralRayleighOptics.hpp"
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

[[nodiscard]] inline double evaluateFiniteTopChapmanSlantColumn(double sampleDensity, double topBoundaryDensity,
                                                                double remainingScaleHeights,
                                                                double inverseCosineZenith,
                                                                double inverseRadiusInScaleHeights,
                                                                double tangentSquared) noexcept {
    const double epsilon = tangentSquared * inverseRadiusInScaleHeights;
    const double moment0 = std::max(0.0, sampleDensity - topBoundaryDensity);
    const double moment1 = std::max(0.0, sampleDensity - (1.0 + remainingScaleHeights) * topBoundaryDensity);
    const double moment2 = std::max(
        0.0, 2.0 * sampleDensity - (2.0 + 2.0 * remainingScaleHeights + remainingScaleHeights * remainingScaleHeights) *
                                       topBoundaryDensity);
    return std::max(0.0, inverseCosineZenith * (moment0 - epsilon * moment1 +
                                                1.5 * epsilon * (epsilon + inverseRadiusInScaleHeights) * moment2));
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
// (returns exact {1,1,1,0} in vacuum).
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
    const double ozoneColumnScale = std::max(0.0, static_cast<double>(optics.stratosphericOzoneAndUpperAtmosphere.x));
    const double ozoneLayerCenterAltitudeMeters =
        std::max(0.0, static_cast<double>(optics.stratosphericOzoneAndUpperAtmosphere.y));
    const double ozoneLayerHalfWidthMeters =
        std::max(0.0, static_cast<double>(optics.stratosphericOzoneAndUpperAtmosphere.z));
    const glm::dvec3 rawAbsorption =
        glm::max(glm::dvec3(optics.absorptionOpticalDepthAndSkyIrradianceBoost), glm::dvec3{0.0});
    const glm::dvec3 troposphericAbsorption =
        glm::max(rawAbsorption - glm::dvec3{0.024, 0.022, 0.0014} * ozoneColumnScale, glm::dvec3{0.0});
    const glm::dvec3 physicalMieAndAbsorption =
        glm::max(glm::dvec3(optics.mieOpticalDepthAndMultiScatterWeight), glm::dvec3{0.0}) + troposphericAbsorption;
    const double groundFogExtinctionPerMeter =
        std::max(0.0, static_cast<double>(optics.lowerBoundaryThermalRadianceAndFogExtinction.w));
    const double groundFogScaleHeightMeters =
        std::max(250.0, static_cast<double>(optics.groundFogAlbedoAndScaleHeightMeters.w));
    const double groundFogVerticalOpticalDepth = groundFogExtinctionPerMeter * groundFogScaleHeightMeters;
    const bool includeMieColumn =
        std::max({physicalMieAndAbsorption.x, physicalMieAndAbsorption.y, physicalMieAndAbsorption.z}) > 1.0e-7;
    const bool includeFogColumn = groundFogVerticalOpticalDepth > 1.0e-7;
    const bool includeStratosphericOzone = ozoneColumnScale > 1.0e-7 && ozoneLayerHalfWidthMeters > 1.0;
    if (std::max({physicalRayleigh.x, physicalRayleigh.y, physicalRayleigh.z}) <= 1.0e-7 && !includeMieColumn &&
        !includeFogColumn && !includeStratosphericOzone) {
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

    const double effectiveSolarZenithCosine = std::max(solarZenithCosine, horizonZenithCosine);
    const double stratosphericOzoneColumn =
        includeStratosphericOzone
            ? (ozoneColumnScale * evaluateStratosphericOzoneSlantColumn(
                                      surfaceAltitudeMeters, effectiveSolarZenithCosine, planetRadiusMeters,
                                      atmosphereTopInScaleHeights * safeScaleHeightMeters,
                                      ozoneLayerCenterAltitudeMeters, ozoneLayerHalfWidthMeters))
            : 0.0;
    const double solarProjectionMeters = effectiveSolarZenithCosine * sampleRadiusMeters;
    const double solarProjectionSquared = solarProjectionMeters * solarProjectionMeters;
    const double impactDistanceSquared = std::max(0.0, sampleRadiusSquared - solarProjectionSquared);
    const double exitDiscriminant =
        (atmosphereRadiusMeters * atmosphereRadiusMeters - sampleRadiusSquared) + solarProjectionSquared;
    const double exitMeters = std::sqrt(std::max(0.0, exitDiscriminant));

    double steepRayWeight = 0.0;
    glm::dvec3 steepColumns{0.0, 0.0, 0.0};
    if (solarProjectionMeters > 0.0 && exitMeters > solarProjectionMeters) {
        const double cosineAtStart = solarProjectionMeters / sampleRadiusMeters;
        const double cosineSquared = std::max(cosineAtStart * cosineAtStart, 1.0e-6);
        const double tangentSquared = std::max(0.0, 1.0 - cosineSquared) / cosineSquared;
        const double inverseRadiusInRayleighScaleHeights = safeScaleHeightMeters / sampleRadiusMeters;
        const double chapmanEpsilon = tangentSquared * inverseRadiusInRayleighScaleHeights;
        steepRayWeight = 1.0 - detail::smoothSolarStep(0.020, 0.035, chapmanEpsilon);
        if (steepRayWeight > 0.0) {
            const double inverseCosine = 1.0 / cosineAtStart;
            const double rayleighTopRemaining =
                std::max(0.0, atmosphereTopInScaleHeights - surfaceAltitudeMeters * inverseRayleighScaleHeight);
            const double rayleighColumn = detail::evaluateFiniteTopChapmanSlantColumn(
                rayleighDensity, std::exp(-atmosphereTopInScaleHeights), rayleighTopRemaining, inverseCosine,
                inverseRadiusInRayleighScaleHeights, tangentSquared);
            double mieColumn = 0.0;
            if (includeMieColumn) {
                const double mieTopInScaleHeights = atmosphereTopInScaleHeights / mieScaleHeightRatio;
                const double mieTopRemaining =
                    std::max(0.0, mieTopInScaleHeights - surfaceAltitudeMeters * inverseMieScaleHeight);
                mieColumn = detail::evaluateFiniteTopChapmanSlantColumn(
                    mieDensity, std::exp(-mieTopInScaleHeights), mieTopRemaining, inverseCosine,
                    inverseRadiusInRayleighScaleHeights * mieScaleHeightRatio, tangentSquared);
            }
            double fogColumn = 0.0;
            if (includeFogColumn) {
                const double fogTopInScaleHeights =
                    atmosphereTopInScaleHeights * safeScaleHeightMeters * inverseFogScaleHeight;
                const double fogTopRemaining =
                    std::max(0.0, fogTopInScaleHeights - surfaceAltitudeMeters * inverseFogScaleHeight);
                fogColumn = detail::evaluateFiniteTopChapmanSlantColumn(
                    fogDensity, std::exp(-fogTopInScaleHeights), fogTopRemaining, inverseCosine,
                    groundFogScaleHeightMeters / sampleRadiusMeters, tangentSquared);
            }
            steepColumns = {rayleighColumn, mieColumn, fogColumn};
            if (steepRayWeight >= 1.0) {
                const glm::dvec3 spectralTransmittance = evaluateSpectralDirectSolarTransmittanceRgb(
                    steepColumns.x, steepColumns.y, groundFogVerticalOpticalDepth * steepColumns.z, physicalRayleigh.y,
                    physicalMieAndAbsorption, stratosphericOzoneColumn);
                return {static_cast<float>(visibleSolarFraction * spectralTransmittance.x),
                        static_cast<float>(visibleSolarFraction * spectralTransmittance.y),
                        static_cast<float>(visibleSolarFraction * spectralTransmittance.z), 0.0f};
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
    const glm::dvec3 spectralTransmittance = evaluateSpectralDirectSolarTransmittanceRgb(
        finalColumns.x, finalColumns.y, groundFogVerticalOpticalDepth * finalColumns.z, physicalRayleigh.y,
        physicalMieAndAbsorption, stratosphericOzoneColumn);
    return {static_cast<float>(visibleSolarFraction * spectralTransmittance.x),
            static_cast<float>(visibleSolarFraction * spectralTransmittance.y),
            static_cast<float>(visibleSolarFraction * spectralTransmittance.z), 0.0f};
}

} // namespace derivean::render::world
