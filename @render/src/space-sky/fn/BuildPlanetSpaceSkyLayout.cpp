#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/fn/LunarEarthshine.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/constant/NominalSolarRadius.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "coronal-density-texture/constant/PredictiveScienceCoronaVolume.hpp"
#include "lighting/fn/AtmosphericOpticalDepth.hpp"
#include "lunar-eclipse/schema/LunarEclipseKind.hpp"
#include "lunar-observation/schema/LunarObservation.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-corona/constant/SaitoQuietSunDensity.hpp"
#include "solar-eclipse/schema/SolarDiscOccultation.hpp"
#include "space-sky/fn/BuildSolarSystemSkyLayout.hpp"
#include "space-sky/fn/ComputeSolarLunarDisplayScale.hpp"

#include <cmath>
#include <numbers>

namespace derivean::render::world {

SpaceSkyLayout buildPlanetSpaceSkyLayout(
    const ::derivean::simulation::astronomy::PlanetSkyAstronomyState& sky,
    const ::derivean::simulation::astronomy::LunarObservation& moon,
    const ::derivean::simulation::astronomy::SolarDiscOccultation& solar,
    ::derivean::simulation::astronomy::LunarEclipseKind lunarEclipse, double planetRadiusMeters,
    const ::derivean::simulation::astronomy::PlanetEarthshineState& planetEarthshine) noexcept {
    using namespace ::derivean::simulation::astronomy;
    using namespace ::derivean::simulation::math;
    const auto& astronomy = sky.planet;
    const auto packDirection = [](const ::derivean::simulation::math::Vector3Double& direction, double value) {
        return glm::vec4{static_cast<float>(direction.coordinateX), static_cast<float>(direction.coordinateY),
                         static_cast<float>(direction.coordinateZ), static_cast<float>(value)};
    };
    const float irradianceScale = static_cast<float>(
        computeAuthoritativeSolarIrradianceScale(astronomy.referenceSolarIrradianceWattsPerSquareMeter));
    SolarOpticsLayout solarOptics{};
    solarOptics.maximumCoronaRadiusAndSolarRadiusMeters.y = static_cast<float>(nominalSolarRadiusMeters);
    // Normalize the linear limb law to the same irradiance reference as the terrain.
    // The projected disk solid angle at one AU gives the center radiance.
    constexpr double limbDarkening = 0.5;
    constexpr double referenceSineRadius = nominalSolarRadiusMeters / astronomicalUnitMeters;
    constexpr double projectedSolidAngleAtOneAstronomicalUnit =
        std::numbers::pi * referenceSineRadius * referenceSineRadius;
    const double centerRadiance =
        irradianceScale / (projectedSolidAngleAtOneAstronomicalUnit * (1.0 - limbDarkening / 3.0));
    if (irradianceScale > 0.0f) {
        // A blackbody at the effective temperature gives the broadband photospheric chromaticity.
        using namespace ::derivean::simulation::material;
        const double surfaceFluxWattsPerSquareMeter =
            astronomy.referenceSolarIrradianceWattsPerSquareMeter / (referenceSineRadius * referenceSineRadius);
        const double effectiveTemperatureKelvin = std::sqrt(
            std::sqrt(surfaceFluxWattsPerSquareMeter / stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth));
        const auto color = computeBlackbodyLinearRgb(effectiveTemperatureKelvin);
        const double luminance = 0.2126 * color.redChannel + 0.7152 * color.greenChannel + 0.0722 * color.blueChannel;
        if (luminance > 0.0) {
            const double radianceScale = centerRadiance / luminance;
            solarOptics.photosphereCenterRadianceAndLimbDarkening = {
                static_cast<float>(color.redChannel * radianceScale),
                static_cast<float>(color.greenChannel * radianceScale),
                static_cast<float>(color.blueChannel * radianceScale), static_cast<float>(limbDarkening)};
        }
    }
    if (sky.solarCorona.densityModel == SolarCoronaDensityModel::PredictiveScienceEclipse2020) {
        solarOptics.coronaNorthAndMinimumRadius =
            packDirection(sky.solarCorona.northDirectionUnit, coronalDensityMinimumSolarRadii);
        solarOptics.maximumCoronaRadiusAndSolarRadiusMeters.x = coronalDensityMaximumSolarRadii;
        solarOptics.coronaPrimeAndVolumeEnabled = packDirection(sky.solarCorona.primeMeridianDirectionUnit, 1.0);
        solarOptics.coronaPositiveLongitudeAndDensityScale = packDirection(
            sky.solarCorona.positiveLongitudeDirectionUnit, coronalDensityReferenceElectronsPerCubicMeter);
        static const float inverseLogRadialRange =
            1.0f / std::log((coronalDensityMaximumSolarRadii - 1.0f) / (coronalDensityMinimumSolarRadii - 1.0f));
        solarOptics.densityVolumeSizeAndInverseLogRadialRange = {
            static_cast<float>(coronalDensityRadiusSampleCount),
            static_cast<float>(coronalDensityColatitudeSampleCount),
            static_cast<float>(coronalDensityLongitudeSampleCount), inverseLogRadialRange};
    } else if (sky.solarCorona.densityModel == SolarCoronaDensityModel::SaitoQuietSun) {
        solarOptics.coronaNorthAndMinimumRadius =
            packDirection(sky.solarCorona.northDirectionUnit, saitoMinimumRadiusInSolarRadii);
        solarOptics.maximumCoronaRadiusAndSolarRadiusMeters.x = static_cast<float>(saitoMaximumRadiusInSolarRadii);
        static_assert(solarOptics.electronDensityTerms.size() == saitoQuietSunDensityTerms.size());
        for (std::size_t termIndex = 0; termIndex < saitoQuietSunDensityTerms.size(); ++termIndex) {
            const auto& term = saitoQuietSunDensityTerms[termIndex];
            solarOptics.electronDensityTerms[termIndex] = {static_cast<float>(term.equatorialElectronsPerCubicMeter),
                                                           static_cast<float>(term.inverseRadiusExponent),
                                                           static_cast<float>(term.latitudeReduction),
                                                           static_cast<float>(term.latitudeSineExponent)};
        }
    }
    const double cosineSpinPhase = std::cos(astronomy.wrappedSpinPhaseRadians);
    const double sineSpinPhase = std::sin(astronomy.wrappedSpinPhaseRadians);
    const auto projectGalacticAxis = [&](double equatorialX, double equatorialY, double equatorialZ) {
        // Convert conventional Z-up equatorial coordinates to DeRivean's Y-up frame,
        // then rotate an inertial direction into the frame fixed to the planet.
        return glm::vec4{
            static_cast<float>(equatorialX * cosineSpinPhase + equatorialY * sineSpinPhase),
            static_cast<float>(equatorialZ),
            static_cast<float>(equatorialX * sineSpinPhase - equatorialY * cosineSpinPhase),
            0.0f,
        };
    };
    const double inversePlanetRadius = 1.0 / planetRadiusMeters;
    const auto& sunPosition = sky.earthCenteredSunPositionMeters;
    const auto& moonPosition = sky.moon.earthCenteredPositionMeters;
    // Exact solar-eclipse penumbra cone vs. planet+atmosphere sphere intersection bound (< 0.1% of lunar orbit):
    // external tangent cone from Sun sphere (R_s) past Moon sphere (R_m) intersects sphere(O, R_bound) iff
    // perpendicular distance h_O * cos(alpha) <= axis projection t_O * sin(alpha) + R_m + R_bound.
    const double sunDistanceMeters = computeVectorLength(sunPosition);
    const double moonDistanceMeters = computeVectorLength(moonPosition);
    const Vector3Double sunToMoonMeters = subtractVectors(moonPosition, sunPosition);
    const double sunToMoonDistanceMeters = computeVectorLength(sunToMoonMeters);
    const double combinedLimbRadiusMeters = nominalSolarRadiusMeters + lunarMeanRadiusMeters;
    bool planetShadowPossible = false;
    if (computeDotProduct(sunPosition, moonPosition) > 0.0 && sunDistanceMeters > nominalSolarRadiusMeters &&
        moonDistanceMeters > lunarMeanRadiusMeters && sunToMoonDistanceMeters > combinedLimbRadiusMeters &&
        moonDistanceMeters < sunDistanceMeters) {
        const double inverseSunToMoonDistance = 1.0 / sunToMoonDistanceMeters;
        const double coneAxisProjectionMeters =
            computeDotProduct(scaleVector(moonPosition, -1.0), sunToMoonMeters) * inverseSunToMoonDistance;
        const double planetAtmosphereBoundingRadiusMeters = planetRadiusMeters * 1.05 + 300'000.0;
        if (coneAxisProjectionMeters > -(planetAtmosphereBoundingRadiusMeters + lunarMeanRadiusMeters)) {
            const Vector3Double sunCrossMoon = computeCrossProduct(sunPosition, moonPosition);
            const double axisPerpendicularDistanceMeters = computeVectorLength(sunCrossMoon) * inverseSunToMoonDistance;
            const double penumbraHalfAngleSine = combinedLimbRadiusMeters * inverseSunToMoonDistance;
            const double penumbraHalfAngleCosine =
                std::sqrt(std::max(0.0, 1.0 - penumbraHalfAngleSine * penumbraHalfAngleSine));
            planetShadowPossible = axisPerpendicularDistanceMeters * penumbraHalfAngleCosine <=
                                   coneAxisProjectionMeters * penumbraHalfAngleSine + lunarMeanRadiusMeters +
                                       planetAtmosphereBoundingRadiusMeters;
        }
    }
    const SolarLunarDisplayRadii displayRadii =
        computeSolarLunarDisplayRadii(solar.solarAngularRadiusRadians, moon.angularRadiusRadians);
    const bool displayedTotalOccultation = isDisplayedSolarDiscTotallyOcculted(
        solar.sunDirectionUnit, moon.directionUnit, displayRadii.displaySolarAngularRadiusRadians,
        displayRadii.displayLunarAngularRadiusRadians);
    const LunarEarthshineState earthshine =
        evaluateLunarEarthshine(moonPosition, sunPosition, planetRadiusMeters, computeVectorLength(moonPosition),
                                irradianceScale, planetEarthshine);
    const double geologicalAgeYears =
        astronomy.geologicalAgeSeconds / ::derivean::simulation::chronology::secondsPerJulianYear;
    // IAU Galactic axis directions in J2000, from the original DeRivean sky (see credits).
    return {
        .sunDirectionAndIrradianceScale = packDirection(solar.sunDirectionUnit, irradianceScale),
        .moonDirectionAndAngularRadius =
            packDirection(moon.directionUnit, displayRadii.displayLunarAngularRadiusRadians),
        .moonSunwardDirectionAndIrradianceScale = packDirection(
            moon.sunwardDirectionUnit, computeAuthoritativeSolarIrradianceScale(moon.incidentSolarWattsPerSquareMeter)),
        .moonPrimeMeridianDirectionAndDistanceMeters =
            packDirection(sky.moon.primeMeridianDirectionUnit, moon.distanceMeters),
        .moonNorthDirectionAndFill = packDirection(sky.moon.northDirectionUnit, 0.0),
        .moonEarthshineColorAndStrength = packDirection(earthshine.colorLinearRgb, earthshine.strength),
        .galacticAxisCenter = projectGalacticAxis(-0.05487556, -0.87343709, -0.48383502),
        .galacticAxisEast = projectGalacticAxis(0.49410943, -0.44482963, 0.74698224),
        .galacticAxisNorth = projectGalacticAxis(-0.86766615, -0.19807637, 0.45598378),
        .eclipseGeometry = {packDirection(scaleVector(sunPosition, inversePlanetRadius),
                                          nominalSolarRadiusMeters * inversePlanetRadius),
                            packDirection(scaleVector(moonPosition, inversePlanetRadius),
                                          lunarMeanRadiusMeters * inversePlanetRadius)},
        .solarDiscAndEclipseModes = {static_cast<float>(std::sin(displayRadii.displaySolarAngularRadiusRadians)),
                                     displayedTotalOccultation ? 1.0f : 0.0f,
                                     lunarEclipse == LunarEclipseKind::None ? 0.0f : 1.0f,
                                     planetShadowPossible ? 1.0f : 0.0f},
        .solarOptics = solarOptics,
        .solarSystem = buildSolarSystemSkyLayout(sky.solarSystem, irradianceScale, geologicalAgeYears),
    };
}

} // namespace derivean::render::world
