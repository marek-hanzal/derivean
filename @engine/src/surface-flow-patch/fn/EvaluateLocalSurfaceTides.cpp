#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double computeInverseCubed(double distanceMeters) noexcept {
    if (!std::isfinite(distanceMeters) || !(distanceMeters > 0.0)) {
        return 0.0;
    }
    const double inverse = 1.0 / distanceMeters;
    return inverse * inverse * inverse;
}

[[nodiscard]] constexpr double legendreSecondDegree(double cosineAngle) noexcept {
    return 0.5 * (3.0 * cosineAngle * cosineAngle - 1.0);
}

} // namespace

LocalAstronomicalTidalForcing evaluateLocalAstronomicalTidalForcing(
    const LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock,
    const simulation::astronomy::PlanetaryOrbitConfiguration* orbitConfigurationOverride) noexcept {
    if (!patch.enableAstronomicalForcing || !(patch.planetRadiusMeters > 0.0)) {
        return {};
    }

    const simulation::astronomy::PlanetaryOrbitConfiguration orbitConfiguration =
        orbitConfigurationOverride != nullptr
            ? *orbitConfigurationOverride
            : (patch.orbitConfiguration.has_value() ? *patch.orbitConfiguration
                                                    : simulation::astronomy::makeInitialOrbitConfiguration());
    const auto sky = simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, liveClock);

    const auto& moonPosition = sky.moon.earthCenteredPositionMeters;
    const double moonDistance = std::sqrt(moonPosition.coordinateX * moonPosition.coordinateX +
                                          moonPosition.coordinateY * moonPosition.coordinateY +
                                          moonPosition.coordinateZ * moonPosition.coordinateZ);
    const glm::dvec3 moonUnit = moonDistance > 0.0 ? glm::dvec3{moonPosition.coordinateX / moonDistance,
                                                                moonPosition.coordinateY / moonDistance,
                                                                moonPosition.coordinateZ / moonDistance}
                                                   : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 sunUnit{sky.planet.sunDirectionUnit.coordinateX, sky.planet.sunDirectionUnit.coordinateY,
                             sky.planet.sunDirectionUnit.coordinateZ};

    const double spinAngularVelocity = std::max(0.0, sky.planet.spinAngularVelocityRadiansPerSecond);
    const glm::dvec3 spinAxisVector{0.0, spinAngularVelocity, 0.0};

    const double lunarMeanMotion =
        sky.moon.siderealPeriodSeconds > 0.0 ? (2.0 * std::numbers::pi / sky.moon.siderealPeriodSeconds) : 0.0;
    const glm::dvec3 lunarOrbitNorthUnit{sky.moon.northDirectionUnit.coordinateX,
                                         sky.moon.northDirectionUnit.coordinateY,
                                         sky.moon.northDirectionUnit.coordinateZ};
    const glm::dvec3 lunarRelativeAngularVelocity = lunarOrbitNorthUnit * lunarMeanMotion - spinAxisVector;
    const glm::dvec3 moonDirectionRate = glm::cross(lunarRelativeAngularVelocity, moonUnit);

    const double solarMeanMotion = orbitConfiguration.orbitalPeriodSeconds > 0.0
                                       ? (2.0 * std::numbers::pi / orbitConfiguration.orbitalPeriodSeconds)
                                       : 0.0;
    const double sineObliquity = std::sin(sky.planet.solarOrbit.axialObliquityRadians);
    const double cosineObliquity = std::cos(sky.planet.solarOrbit.axialObliquityRadians);
    const double sineSpin = std::sin(sky.planet.wrappedSpinPhaseRadians);
    const double cosineSpin = std::cos(sky.planet.wrappedSpinPhaseRadians);
    const glm::dvec3 eclipticNorthUnit{-sineSpin * sineObliquity, cosineObliquity, cosineSpin * sineObliquity};
    const glm::dvec3 solarRelativeAngularVelocity = eclipticNorthUnit * solarMeanMotion - spinAxisVector;
    const glm::dvec3 sunDirectionRate = glm::cross(solarRelativeAngularVelocity, sunUnit);

    const double gravitationalConstant =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double lunarParameter = gravitationalConstant * std::max(0.0, orbitConfiguration.moonMassKilograms);
    // IAU 2015 nominal solar gravitational parameter GM_sun [m^3/s^2].
    constexpr double solarParameter = 1.3271244e20;
    const double radiusSquared = patch.planetRadiusMeters * patch.planetRadiusMeters;

    const double lunarPotentialAmplitude = lunarParameter * radiusSquared * computeInverseCubed(moonDistance);
    const double solarPotentialAmplitude =
        solarParameter * radiusSquared * computeInverseCubed(sky.planet.sunDistanceMeters);
    const double equilibriumBulgeMeters =
        patch.surfaceGravityMetersPerSecondSquared > 0.0
            ? ((lunarPotentialAmplitude + solarPotentialAmplitude) / patch.surfaceGravityMetersPerSecondSquared)
            : 0.0;

    const double sunCosine = std::max(0.0, glm::dot(patch.centerDirectionUnit, sunUnit));
    const double distanceRatio = sky.planet.sunDistanceMeters > 0.0
                                     ? (simulation::astronomy::astronomicalUnitMeters / sky.planet.sunDistanceMeters)
                                     : 1.0;
    const double subsolarIrradiance =
        sky.planet.referenceSolarIrradianceWattsPerSquareMeter * (distanceRatio * distanceRatio);
    const double localSolarIrradiance = subsolarIrradiance * sunCosine;

    return LocalAstronomicalTidalForcing{
        .equilibriumTidalBulgeMeters = equilibriumBulgeMeters,
        .lunarTidalPotentialScale = lunarPotentialAmplitude,
        .solarTidalPotentialScale = solarPotentialAmplitude,
        .planetSpinAngularVelocityRadiansPerSecond = spinAngularVelocity,
        .lunarSemidiurnalFrequencyRadiansPerSecond = 2.0 * glm::length(lunarRelativeAngularVelocity),
        .solarSemidiurnalFrequencyRadiansPerSecond = 2.0 * glm::length(solarRelativeAngularVelocity),
        .moonDirectionUnit = moonUnit,
        .moonDirectionRatePerSecond = moonDirectionRate,
        .sunDirectionUnit = sunUnit,
        .sunDirectionRatePerSecond = sunDirectionRate,
        .solarIrradianceWattsPerSquareMeter = localSolarIrradiance,
        .subsolarIrradianceWattsPerSquareMeter = subsolarIrradiance,
    };
}

double evaluateAbsoluteTidalPotentialJoulesPerKilogram(const LocalAstronomicalTidalForcing& forcing,
                                                       glm::dvec3 directionUnit) noexcept {
    const double moonCosine = std::clamp(glm::dot(directionUnit, forcing.moonDirectionUnit), -1.0, 1.0);
    const double sunCosine = std::clamp(glm::dot(directionUnit, forcing.sunDirectionUnit), -1.0, 1.0);
    return -(forcing.lunarTidalPotentialScale * legendreSecondDegree(moonCosine) +
             forcing.solarTidalPotentialScale * legendreSecondDegree(sunCosine));
}

double evaluateRelativeTidalPotentialJoulesPerKilogram(const LocalAstronomicalTidalForcing& forcing,
                                                       glm::dvec3 cellDirectionUnit,
                                                       double centerTidalPotentialJoulesPerKilogram) noexcept {
    return evaluateAbsoluteTidalPotentialJoulesPerKilogram(forcing, cellDirectionUnit) -
           centerTidalPotentialJoulesPerKilogram;
}

} // namespace derivean::engine::surfaceFlowPatch
