#include "lunar-light/fn/EvaluateLunarSurfaceLight.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-light/fn/LunarReflectance.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-horizon/fn/ComputePlanetHorizon.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

namespace {

constexpr int discRingCount = 24;
constexpr int samplesPerRing = 96;

} // namespace

LunarSurfaceLight evaluateLunarSurfaceLight(const PlanetSkyAstronomyState& sky,
                                            const math::Vector3Double& surfacePositionMeters,
                                            const math::Vector3Double& surfaceNormal,
                                            double planetRadiusMeters) noexcept {
    using namespace math;
    const auto toMoon = subtractVectors(sky.moon.earthCenteredPositionMeters, surfacePositionMeters);
    const double moonDistanceMeters = computeVectorLength(toMoon);
    if (!(moonDistanceMeters > lunarMeanRadiusMeters && std::isfinite(moonDistanceMeters))) {
        return {};
    }

    const double sineRadius = lunarMeanRadiusMeters / moonDistanceMeters;
    LunarSurfaceLight light{.directionUnit = scaleVector(toMoon, 1.0 / moonDistanceMeters),
                            .angularRadiusRadians = std::asin(sineRadius)};
    const auto horizon = computePlanetHorizon(surfacePositionMeters, planetRadiusMeters);
    const double solarIrradiance = sky.planet.solarConstantWattsPerSquareMeter;
    if (!horizon || !(solarIrradiance > 0.0 && std::isfinite(solarIrradiance))) {
        return light;
    }

    const auto& moonDirection = light.directionUnit;
    const double zenithCosine = std::clamp(computeDotProduct(moonDirection, horizon->upDirectionUnit), -1.0, 1.0);
    const double cosineRadius = std::sqrt(1.0 - sineRadius * sineRadius);
    const double altitudeSpread = sineRadius * std::sqrt(1.0 - zenithCosine * zenithCosine);
    if (zenithCosine < cosineRadius &&
        zenithCosine * cosineRadius + altitudeSpread <= horizon->minimumVisibleAltitudeSine) {
        return light;
    }
    const bool crossesHorizon = zenithCosine <= -cosineRadius ||
                                zenithCosine * cosineRadius - altitudeSpread <= horizon->minimumVisibleAltitudeSine;

    const auto eclipse = evaluateLunarEclipse(sky, planetRadiusMeters);
    if (eclipse == LunarEclipseKind::Total) {
        return light;
    }
    const auto moonToSun = subtractVectors(sky.earthCenteredSunPositionMeters, sky.moon.earthCenteredPositionMeters);
    const double sunDistanceMeters = computeVectorLength(moonToSun);
    if (!(sunDistanceMeters > 0.0 && std::isfinite(sunDistanceMeters))) {
        return light;
    }
    const auto sunward = scaleVector(moonToSun, 1.0 / sunDistanceMeters);
    const auto solarProjection = projectOntoTangentPlane(sunward, moonDirection);
    const double phaseSine = computeVectorLength(solarProjection);
    const double phaseCosine = -computeDotProduct(sunward, moonDirection);
    const double phaseAngle = std::atan2(phaseSine, phaseCosine);

    // In a crescent the illuminated region reaches the visible disk only where
    // the lunar surface normal is at least phaseAngle - pi/2 from the sub-observer
    // direction. Convert that last illuminated normal to its emission cosine.
    double maximumEmissionCosine = 1.0;
    if (phaseCosine < 0.0) {
        if (phaseSine <= sineRadius) {
            return light;
        }
        maximumEmissionCosine =
            (phaseSine - sineRadius) / std::sqrt(1.0 + sineRadius * sineRadius - 2.0 * sineRadius * phaseSine);
    }

    const auto referenceUp =
        std::abs(moonDirection.coordinateY) < 0.9 ? Vector3Double{0.0, 1.0, 0.0} : Vector3Double{1.0, 0.0, 0.0};
    const auto towardSun = phaseSine > 1.0e-12 ? scaleVector(solarProjection, 1.0 / phaseSine)
                                               : normalizeVector(computeCrossProduct(referenceUp, moonDirection));
    const auto acrossSun = computeCrossProduct(moonDirection, towardSun);
    const auto receiverNormal = normalizeVector(surfaceNormal);
    const double emissionStep = maximumEmissionCosine / discRingCount;
    double facingSum = 0.0;
    double surfaceSum = 0.0;
    for (int ring = 0; ring < discRingCount; ++ring) {
        const double emissionCosine = (ring + 0.5) * emissionStep;
        const double projectedRadius = std::sqrt(1.0 - emissionCosine * emissionCosine);
        const double offsetSine = sineRadius * projectedRadius;
        const double offsetCosine = std::sqrt(1.0 - offsetSine * offsetSine);
        // Angle between the lunar normal and the sub-observer direction.
        const double normalSine = projectedRadius * (offsetCosine - sineRadius * emissionCosine);
        const double normalCosine = offsetSine * projectedRadius + offsetCosine * emissionCosine;
        const double incidenceOffset = normalCosine * phaseCosine;
        const double incidenceAmplitude = normalSine * phaseSine;
        if (incidenceOffset + incidenceAmplitude <= 0.0) {
            continue;
        }
        const double litHalfAngle =
            incidenceOffset >= incidenceAmplitude ? std::numbers::pi : std::acos(-incidenceOffset / incidenceAmplitude);
        const double angleStep = 2.0 * litHalfAngle / samplesPerRing;
        const double stepSine = std::sin(angleStep);
        const double stepCosine = std::cos(angleStep);
        double angleSine = std::sin(-litHalfAngle + 0.5 * angleStep);
        double angleCosine = std::cos(-litHalfAngle + 0.5 * angleStep);
        // The projected area measure is 2 * cos(emission) d cos(emission).
        // Integrate only the lit arc so a narrow crescent cannot fall between samples.
        const double areaWeight =
            2.0 * emissionCosine * emissionStep * litHalfAngle / (std::numbers::pi * samplesPerRing);
        for (int sector = 0; sector < samplesPerRing; ++sector) {
            const auto tangent = addVectors(scaleVector(towardSun, angleCosine), scaleVector(acrossSun, angleSine));
            const double incidenceCosine = std::max(0.0, incidenceOffset + incidenceAmplitude * angleCosine);
            const double nextSine = angleSine * stepCosine + angleCosine * stepSine;
            angleCosine = angleCosine * stepCosine - angleSine * stepSine;
            angleSine = nextSine;

            const auto ray = addVectors(scaleVector(moonDirection, offsetCosine), scaleVector(tangent, offsetSine));
            if (crossesHorizon &&
                computeDotProduct(ray, horizon->upDirectionUnit) <= horizon->minimumVisibleAltitudeSine) {
                continue;
            }

            // Lommel–Seeliger reflection normalized to the full-phase disk.
            double reflectance = areaWeight * 2.0 * incidenceCosine / (incidenceCosine + emissionCosine);
            if (eclipse != LunarEclipseKind::None) {
                const auto lunarNormal =
                    subtractVectors(scaleVector(tangent, normalSine), scaleVector(moonDirection, normalCosine));
                const auto reflectingPosition =
                    addVectors(sky.moon.earthCenteredPositionMeters, scaleVector(lunarNormal, lunarMeanRadiusMeters));
                reflectance *= computeLunarDirectSunlightFraction(sky, reflectingPosition, planetRadiusMeters);
            }
            facingSum += reflectance;
            // Projected disk areas already include one cosine for the plane facing
            // the Moon. Transfer each ray onto the requested surface normal.
            surfaceSum += reflectance * std::max(0.0, computeDotProduct(ray, receiverNormal)) / offsetCosine;
        }
    }

    const double solarDistanceScale = astronomicalUnitMeters / sunDistanceMeters;
    const double irradianceScale = solarIrradiance * solarDistanceScale * solarDistanceScale * lunarGeometricAlbedo *
                                   computeLunarScatteringPhaseFactor(phaseAngle) * sineRadius * sineRadius;
    light.facingMoonWattsPerSquareMeter = facingSum * irradianceScale;
    light.ontoSurfaceWattsPerSquareMeter = surfaceSum * irradianceScale;
    return light;
}

} // namespace derivean::simulation::astronomy
