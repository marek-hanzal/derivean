#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::seismicMechanics {

double computeNewmarkCriticalAccelerationRatio(double slopeAngleRadians, double internalFrictionCoefficient) noexcept {
    const double clampedSlope = std::clamp(slopeAngleRadians, 0.0, 0.49 * std::numbers::pi);
    return (std::max(internalFrictionCoefficient, 0.1) - std::tan(clampedSlope)) * std::cos(clampedSlope);
}

PersistentSeismicFissureEdit buildBrittleSeismicFissureEdit(
    std::uint64_t eventIdentifier, const surfaceBolides::ExactBolideTimestamp& ruptureTimestamp,
    const glm::dvec3& centerDirectionUnit, const glm::dvec3& strikeAxisUnit, double planetRadiusMeters,
    double momentMagnitude, const LocalCrustalElasticProperties& elasticProperties,
    const AuthoritativeMeltAvailabilitySample& meltAvailability) noexcept {
    const glm::dvec3 normalUnit = glm::normalize(centerDirectionUnit);
    const glm::dvec3 projectedStrike = strikeAxisUnit - glm::dot(strikeAxisUnit, normalUnit) * normalUnit;
    const glm::dvec3 reference = std::abs(normalUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 strikeUnit = glm::length(projectedStrike) > 1.0e-6
                                      ? glm::normalize(projectedStrike)
                                      : glm::normalize(glm::cross(reference, normalUnit));
    const glm::dvec3 crossUnit = glm::normalize(glm::cross(normalUnit, strikeUnit));
    const double safeRadius = std::max(planetRadiusMeters, 10'000.0);
    const double magnitudeScale = std::clamp((momentMagnitude - 3.0) / 3.0, 0.25, 1.5);
    const double halfLengthMeters = std::clamp(12.0 + 14.0 * magnitudeScale, 12.0, 32.0);
    const double maximumHalfWidthMeters = std::clamp(0.85 + 0.75 * magnitudeScale, 0.75, 2.0);
    const double maximumDepthMeters = std::clamp(2.25 + 1.75 * magnitudeScale, 2.0, 4.5);
    const double branchHalfLengthMeters = 0.42 * halfLengthMeters;
    const double boundingRadiusMeters = halfLengthMeters + maximumHalfWidthMeters * 2.5 + 3.0;
    const double angularExtentRadians = std::min(boundingRadiusMeters / safeRadius, std::numbers::pi);
    const std::uint64_t roughnessSeed =
        simulation::crustalImpacts::advanceDeterministicImpactHash(eventIdentifier ^ 0xF15504EULL);

    const bool emergentMelt = meltAvailability.hasAuthoritativeShallowMelt &&
                              meltAvailability.meltTemperatureKelvin >= meltAvailability.solidusTemperatureKelvin &&
                              meltAvailability.availableMeltThicknessMeters > 0.0;
    double radiativeCoolingRate = 0.0;
    if (emergentMelt) {
        constexpr double effectiveCrustMeters = 0.012;
        radiativeCoolingRate =
            (3.0 * meltAvailability.thermalEmissivity *
             surfaceBolides::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
            (std::max(meltAvailability.densityKilogramsPerCubicMeter, 1000.0) *
             std::max(meltAvailability.specificHeatJoulesPerKilogramKelvin, 300.0) * effectiveCrustMeters);
    }

    const glm::vec3 wallAlbedo =
        glm::clamp(elasticProperties.surfaceMatteAlbedoRgb * 0.65f, glm::vec3{0.045f}, glm::vec3{0.24f});
    const glm::vec3 floorAlbedo = emergentMelt ? meltAvailability.meltMatteAlbedoRgb
                                               : glm::clamp(wallAlbedo * 0.72f, glm::vec3{0.038f}, glm::vec3{0.18f});
    return PersistentSeismicFissureEdit{
        .eventIdentifier = eventIdentifier,
        .ruptureTimestamp = ruptureTimestamp,
        .centerDirectionUnit = normalUnit,
        .strikeAxisUnit = strikeUnit,
        .crossAxisUnit = crossUnit,
        .boundingCenterDirection = {normalUnit.x, normalUnit.y, normalUnit.z},
        .planetRadiusMeters = safeRadius,
        .boundingRadiusMeters = boundingRadiusMeters,
        .minimumNormalDot = std::cos(angularExtentRadians),
        .halfLengthMeters = halfLengthMeters,
        .maximumHalfWidthMeters = maximumHalfWidthMeters,
        .maximumDepthMeters = maximumDepthMeters,
        .branchStartNormalizedAlong = (roughnessSeed & 1U) ? 0.18 : -0.18,
        .branchHalfLengthMeters = branchHalfLengthMeters,
        .branchAngleRadians = (roughnessSeed & 2U) ? 0.46 : -0.46,
        .roughnessSeed = roughnessSeed,
        .fracturedWallMatteAlbedoRgb = wallAlbedo,
        .floorMatteAlbedoRgb = floorAlbedo,
        .hasEmergentMelt = emergentMelt,
        .emergentMeltInitialTemperatureKelvin = emergentMelt ? meltAvailability.meltTemperatureKelvin : 0.0,
        .ambientFloorTemperatureKelvin = std::max(meltAvailability.surfaceSkinTemperatureKelvin, 120.0),
        .radiativeCoolingRateCoefficient = radiativeCoolingRate,
        .emergentMeltFillDepthMeters =
            emergentMelt ? std::clamp(meltAvailability.availableMeltThicknessMeters, 0.25, 1.0) : 0.0,
    };
}

VolumetricPlumeInstance buildImpactVolumetricPlumeInstance(
    const surfaceBolides::UpcomingBolideForecast& forecast, const glm::dvec3& impactGroundWorldPositionMeters,
    const glm::vec3& targetMatteAlbedoRgb, double peakShockTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double atmosphericPressureScale, bool hitMobileLiquid) noexcept {
    const glm::dvec3 upUnit = glm::normalize(impactGroundWorldPositionMeters);
    const glm::dvec3 reference = std::abs(upUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 eastUnit = glm::normalize(glm::cross(reference, upUnit));
    const glm::dvec3 southUnit = glm::cross(eastUnit, upUnit);
    const double rimRadius = std::max(static_cast<double>(forecast.predictedCrater.rimRadiusMeters),
                                      4.5 * std::max(forecast.projectileDiameterMeters, 1.0));
    const float characteristicRadius = static_cast<float>(std::clamp(rimRadius * 1.15, 8.0, 95.0));
    const float characteristicHeight = static_cast<float>(std::clamp(rimRadius * 1.45, 12.0, 120.0));
    const float lifetimeSeconds = static_cast<float>(
        std::clamp(2.8 + 0.025 * rimRadius + 1.2 * std::clamp(atmosphericPressureScale, 0.0, 2.0), 2.8, 6.0));
    const glm::vec3 plumeAlbedo = hitMobileLiquid
                                      ? glm::vec3{0.08f, 0.055f, 0.042f}
                                      : glm::clamp(targetMatteAlbedoRgb * 1.12f, glm::vec3{0.08f}, glm::vec3{0.34f});

    return VolumetricPlumeInstance{
        .worldCenterMeters = impactGroundWorldPositionMeters,
        .localUpUnit = upUnit,
        .localEastUnit = eastUnit,
        .localSouthUnit = southUnit,
        .plumeKind = VolumetricPlumeKind::ImpactPlasmaAndCurtain,
        .elapsedAgeSeconds = 0.0f,
        .totalLifetimeSeconds = lifetimeSeconds,
        .characteristicRadiusMeters = characteristicRadius,
        .characteristicHeightMeters = characteristicHeight,
        .peakTemperatureKelvin =
            static_cast<float>(std::clamp(std::max(peakShockTemperatureKelvin + 900.0, 2900.0), 2400.0, 3600.0)),
        .surfaceGravityMetersPerSecondSquared =
            static_cast<float>(std::clamp(surfaceGravityMetersPerSecondSquared, 0.5, 50.0)),
        .atmosphericPressureScale = static_cast<float>(std::max(atmosphericPressureScale, 0.0)),
        .dustDensityScale = hitMobileLiquid ? 0.90f : 1.15f,
        .emergentMeltGlowTemperatureKelvin =
            hitMobileLiquid ? static_cast<float>(std::max(peakShockTemperatureKelvin, 1850.0)) : 0.0f,
        .dustMatteAlbedoRgb = plumeAlbedo,
        .randomSeed = static_cast<std::uint32_t>(forecast.eventIdentifier & 0xFFFFFFFFULL),
    };
}

VolumetricPlumeInstance buildFissureVolumetricPlumeInstance(const PersistentSeismicFissureEdit& fissure,
                                                            const glm::dvec3& groundWorldPositionMeters,
                                                            double surfaceGravityMetersPerSecondSquared,
                                                            double atmosphericPressureScale) noexcept {
    return VolumetricPlumeInstance{
        .worldCenterMeters = groundWorldPositionMeters,
        .localUpUnit = fissure.centerDirectionUnit,
        .localEastUnit = fissure.strikeAxisUnit,
        .localSouthUnit = fissure.crossAxisUnit,
        .plumeKind = VolumetricPlumeKind::FissureDustAndVapor,
        .elapsedAgeSeconds = 0.0f,
        .totalLifetimeSeconds = fissure.hasEmergentMelt ? 8.5f : 5.0f,
        .characteristicRadiusMeters = static_cast<float>(fissure.halfLengthMeters),
        .characteristicHeightMeters = static_cast<float>(std::clamp(0.45 * fissure.halfLengthMeters, 6.0, 18.0)),
        .peakTemperatureKelvin =
            fissure.hasEmergentMelt ? static_cast<float>(fissure.emergentMeltInitialTemperatureKelvin) : 0.0f,
        .surfaceGravityMetersPerSecondSquared =
            static_cast<float>(std::clamp(surfaceGravityMetersPerSecondSquared, 0.5, 50.0)),
        .atmosphericPressureScale = static_cast<float>(std::max(atmosphericPressureScale, 0.0)),
        .dustDensityScale = fissure.hasEmergentMelt ? 1.05f : 0.85f,
        .emergentMeltGlowTemperatureKelvin =
            fissure.hasEmergentMelt ? static_cast<float>(fissure.emergentMeltInitialTemperatureKelvin) : 0.0f,
        .dustMatteAlbedoRgb =
            glm::clamp(fissure.fracturedWallMatteAlbedoRgb * 1.15f, glm::vec3{0.07f}, glm::vec3{0.30f}),
        .randomSeed = static_cast<std::uint32_t>(fissure.roughnessSeed & 0xFFFFFFFFULL),
    };
}

} // namespace derivean::engine::seismicMechanics
