#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::seismicMechanics {
namespace {

constexpr std::uint64_t tectonicBucketWidthWholeSeconds = 60ULL;
constexpr std::uint64_t tectonicSeismicDomainSalt = 0x5E15A1C47B29F311ULL;

[[nodiscard]] glm::dvec3 buildPerpendicularStrikeAxis(const glm::dvec3& normalUnit, double azimuthRadians) noexcept {
    const glm::dvec3 reference = std::abs(normalUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 tangentFirst = glm::normalize(glm::cross(reference, normalUnit));
    const glm::dvec3 tangentSecond = glm::cross(normalUnit, tangentFirst);
    return glm::normalize(tangentFirst * std::cos(azimuthRadians) + tangentSecond * std::sin(azimuthRadians));
}

} // namespace

double computeKanamoriMomentMagnitude(double seismicMomentNewtonMeters) noexcept {
    if (!(seismicMomentNewtonMeters > 1.0)) {
        return 0.0;
    }
    return kanamoriMagnitudeScaleFactor * (std::log10(seismicMomentNewtonMeters) - kanamoriMomentLogOffset);
}

double computeSeismicMomentFromMagnitude(double momentMagnitude) noexcept {
    return std::pow(10.0, kanamoriInverseMagnitudeScaleFactor * momentMagnitude + kanamoriMomentLogOffset);
}

SeismicWaveEvent buildSeismicWaveFromBolideImpact(const surfaceBolides::UpcomingBolideForecast& forecast,
                                                  const LocalCrustalElasticProperties& elasticProperties,
                                                  double planetRadiusMeters,
                                                  double surfaceGravityMetersPerSecondSquared) noexcept {
    const glm::dvec3 epicenterUnit =
        glm::normalize(glm::dvec3{forecast.impactDirectionUnit.coordinateX, forecast.impactDirectionUnit.coordinateY,
                                  forecast.impactDirectionUnit.coordinateZ});
    const double kineticEnergyJoules = std::max(forecast.kineticEnergyJoules, 1.0e6);
    const double radiatedEnergyJoules = bolideSeismicEfficiencyFactor * kineticEnergyJoules;
    const double seismicMomentNewtonMeters = seismicEnergyToMomentRatio * radiatedEnergyJoules;
    const double momentMagnitude = computeKanamoriMomentMagnitude(seismicMomentNewtonMeters);
    const double rimDiameterMeters = std::max(2.0 * static_cast<double>(forecast.predictedCrater.rimRadiusMeters), 6.0);
    const double sourceDurationSeconds = std::clamp(
        0.45 * std::sqrt(rimDiameterMeters / std::max(surfaceGravityMetersPerSecondSquared, 1.0)), 0.35, 2.5);
    const double dominantFrequencyHertz = std::clamp(2.6 / sourceDurationSeconds, 1.2, 6.5);
    const double hypocenterDepthMeters =
        std::max(3.0, 0.5 * static_cast<double>(forecast.predictedCrater.excavationDepthMeters));

    return SeismicWaveEvent{
        .eventIdentifier = forecast.eventIdentifier ^ 0xB011DE5E15A1CULL,
        .sourceKind = SeismicEventSourceKind::BolideImpact,
        .originTimestamp = forecast.impactTimestamp,
        .epicenterDirectionUnit = epicenterUnit,
        .strikeAxisUnit = buildPerpendicularStrikeAxis(epicenterUnit, forecast.impactAzimuthRadians),
        .planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0),
        .hypocenterDepthMeters = hypocenterDepthMeters,
        .seismicMomentNewtonMeters = seismicMomentNewtonMeters,
        .momentMagnitude = momentMagnitude,
        .radiatedSeismicEnergyJoules = radiatedEnergyJoules,
        .primaryWaveSpeedMetersPerSecond = elasticProperties.primaryWaveSpeedMetersPerSecond,
        .shearWaveSpeedMetersPerSecond = elasticProperties.shearWaveSpeedMetersPerSecond,
        .rayleighWaveSpeedMetersPerSecond = elasticProperties.rayleighWaveSpeedMetersPerSecond,
        .crustDensityKilogramsPerCubicMeter = elasticProperties.densityKilogramsPerCubicMeter,
        .dominantFrequencyHertz = dominantFrequencyHertz,
        .sourceDurationSeconds = sourceDurationSeconds,
        .qualityFactorPrimary = defaultPrimaryWaveQualityFactor,
        .qualityFactorShear = defaultShearWaveQualityFactor,
        .qualityFactorRayleigh = defaultRayleighWaveQualityFactor,
        .coseismicVerticalOffsetMeters = 0.0,
        .faultLengthMeters = rimDiameterMeters,
        .faultWidthMeters = rimDiameterMeters,
        .maximumPropagationLifetimeSeconds = std::clamp(12.0 + 4.0 * std::max(momentMagnitude, 1.0), 12.0, 40.0),
    };
}

SeismicWaveEvent buildTectonicSeismicWaveEvent(std::uint64_t eventIdentifier,
                                               const surfaceBolides::ExactBolideTimestamp& originTimestamp,
                                               const glm::dvec3& epicenterDirectionUnit,
                                               const glm::dvec3& strikeAxisUnit, double momentMagnitude,
                                               double hypocenterDepthMeters,
                                               const LocalCrustalElasticProperties& elasticProperties,
                                               double planetRadiusMeters) noexcept {
    const glm::dvec3 normalUnit = glm::normalize(epicenterDirectionUnit);
    const glm::dvec3 projectedStrike = strikeAxisUnit - glm::dot(strikeAxisUnit, normalUnit) * normalUnit;
    const glm::dvec3 safeStrike = glm::length(projectedStrike) > 1.0e-6 ? glm::normalize(projectedStrike)
                                                                        : buildPerpendicularStrikeAxis(normalUnit, 0.0);
    const double clampedMagnitude = std::clamp(momentMagnitude, 1.5, 8.8);
    const double seismicMomentNewtonMeters = computeSeismicMomentFromMagnitude(clampedMagnitude);
    const double radiatedEnergyJoules = seismicMomentNewtonMeters / seismicEnergyToMomentRatio;
    // Wells & Coppersmith (1994) empirical rupture length & slip scaling: log10(L_km) ~= -2.44 + 0.59 * Mw.
    const double faultLengthMeters =
        std::clamp(1000.0 * std::pow(10.0, -2.44 + 0.59 * clampedMagnitude), 30.0, 250'000.0);
    const double faultWidthMeters = std::clamp(0.45 * faultLengthMeters, 20.0, 25'000.0);
    const double averageSlipMeters =
        seismicMomentNewtonMeters /
        std::max(elasticProperties.shearModulusPascals * faultLengthMeters * faultWidthMeters, 1.0);
    const double coseismicVerticalOffsetMeters = std::clamp(0.45 * averageSlipMeters, 0.0, 4.5);
    const double ruptureDurationSeconds = std::clamp(
        faultLengthMeters / std::max(0.78 * elasticProperties.shearWaveSpeedMetersPerSecond, 500.0), 0.5, 12.0);
    const double dominantFrequencyHertz = std::clamp(1.8 / std::sqrt(ruptureDurationSeconds), 0.55, 4.5);

    return SeismicWaveEvent{
        .eventIdentifier = eventIdentifier,
        .sourceKind = SeismicEventSourceKind::TectonicFaultRupture,
        .originTimestamp = originTimestamp,
        .epicenterDirectionUnit = normalUnit,
        .strikeAxisUnit = safeStrike,
        .planetRadiusMeters = std::max(planetRadiusMeters, 10'000.0),
        .hypocenterDepthMeters = std::clamp(hypocenterDepthMeters, 20.0, 35'000.0),
        .seismicMomentNewtonMeters = seismicMomentNewtonMeters,
        .momentMagnitude = clampedMagnitude,
        .radiatedSeismicEnergyJoules = radiatedEnergyJoules,
        .primaryWaveSpeedMetersPerSecond = elasticProperties.primaryWaveSpeedMetersPerSecond,
        .shearWaveSpeedMetersPerSecond = elasticProperties.shearWaveSpeedMetersPerSecond,
        .rayleighWaveSpeedMetersPerSecond = elasticProperties.rayleighWaveSpeedMetersPerSecond,
        .crustDensityKilogramsPerCubicMeter = elasticProperties.densityKilogramsPerCubicMeter,
        .dominantFrequencyHertz = dominantFrequencyHertz,
        .sourceDurationSeconds = ruptureDurationSeconds,
        .qualityFactorPrimary = defaultPrimaryWaveQualityFactor,
        .qualityFactorShear = defaultShearWaveQualityFactor,
        .qualityFactorRayleigh = defaultRayleighWaveQualityFactor,
        .coseismicVerticalOffsetMeters = coseismicVerticalOffsetMeters,
        .faultLengthMeters = faultLengthMeters,
        .faultWidthMeters = faultWidthMeters,
        .maximumPropagationLifetimeSeconds = std::clamp(14.0 + 4.5 * clampedMagnitude, 15.0, 55.0),
    };
}

std::vector<SeismicWaveEvent> generateTectonicSeismicEventsInInterval(
    std::uint64_t planetSeed, const surfaceBolides::ExactBolideTimestamp& windowStart,
    const surfaceBolides::ExactBolideTimestamp& windowEnd, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief* relief, const glm::dvec3& observerDirectionUnit, double planetRadiusMeters) {
    using namespace simulation::crustalImpacts;
    std::vector<SeismicWaveEvent> events;
    if (!(windowStart < windowEnd) || relief == nullptr || relief->planetaryCells == nullptr ||
        relief->planetaryCells->grid == nullptr || relief->planetaryCells->crustalSurface == nullptr) {
        return events;
    }

    const glm::dvec3 normalizedObserver = glm::normalize(observerDirectionUnit);
    const LocalCrustalElasticProperties localElastic =
        sampleLocalCrustalElasticProperties(snapshot, relief, normalizedObserver);
    if (!(localElastic.strainRateInvariantPerSecond > minimumSeismicStrainRatePerSecond)) {
        return events;
    }

    // Kostrov (1974) seismic moment rate integrated over the observer's local fault-zone neighborhood.
    const double brittleCouplingFraction = 0.25 + 0.75 * std::clamp(localElastic.plasticDamage, 0.0, 1.0);
    const double neighborhoodAreaSquareMeters =
        std::numbers::pi * tectonicSeismicObserverRangeMeters * tectonicSeismicObserverRangeMeters;
    const double momentRateNewtonMetersPerSecond = localElastic.shearModulusPascals * neighborhoodAreaSquareMeters *
                                                   seismogenicBrittleCrustThicknessMeters *
                                                   localElastic.strainRateInvariantPerSecond * brittleCouplingFraction;
    // Gutenberg-Richter (b = 1.0) expected rate of events with Mw >= 3.2 matching the authoritative moment rate.
    constexpr double minimumScheduledMagnitude = 3.2;
    const double minimumEventMoment = computeSeismicMomentFromMagnitude(minimumScheduledMagnitude);
    const double expectedEventsPerBucket = std::clamp(
        (momentRateNewtonMetersPerSecond * tectonicSeismicTimeBucketSeconds) / (3.0 * minimumEventMoment), 0.0, 2.0);
    if (!(expectedEventsPerBucket > 1.0e-7)) {
        return events;
    }

    const auto& planetary = *relief->planetaryCells;
    const std::uint32_t observerCellIndex = world::voronoiSphere::locateVoronoiCell(
        *planetary.grid, {normalizedObserver.x, normalizedObserver.y, normalizedObserver.z});
    const std::uint64_t firstBucket = static_cast<std::uint64_t>(std::max<std::int64_t>(windowStart.wholeSeconds, 0)) /
                                      tectonicBucketWidthWholeSeconds;
    const std::uint64_t lastBucket =
        static_cast<std::uint64_t>(std::max<std::int64_t>(windowEnd.wholeSeconds, 0)) / tectonicBucketWidthWholeSeconds;

    for (std::uint64_t bucketIndex = firstBucket; bucketIndex <= lastBucket; ++bucketIndex) {
        std::uint64_t hashState = advanceDeterministicImpactHash(
            planetSeed ^ (bucketIndex * 0x9E3779B97F4A7C15ULL) ^
            (static_cast<std::uint64_t>(observerCellIndex) * 0xBF58476D1CE4E5B9ULL) ^ tectonicSeismicDomainSalt);
        const double eventRoll = hashToUnitOpenClosedDouble(hashState);
        const double eventProbability = -std::expm1(-expectedEventsPerBucket);
        if (eventRoll >= eventProbability) {
            continue;
        }
        hashState = advanceDeterministicImpactHash(hashState);
        const double offsetSeconds = hashToUnitOpenClosedDouble(hashState) * tectonicSeismicTimeBucketSeconds;
        const surfaceBolides::ExactBolideTimestamp originTimestamp = surfaceBolides::advanceBolideTimestamp(
            surfaceBolides::ExactBolideTimestamp{
                static_cast<std::int64_t>(bucketIndex * tectonicBucketWidthWholeSeconds), 0.0},
            offsetSeconds);
        if (!(originTimestamp >= windowStart && originTimestamp < windowEnd)) {
            continue;
        }

        hashState = advanceDeterministicImpactHash(hashState);
        const double uniformMagnitude = std::max(hashToUnitOpenClosedDouble(hashState), 1.0e-4);
        // Gutenberg-Richter b = 1.0 exponential tail above minimumScheduledMagnitude.
        const double magnitude =
            std::clamp(minimumScheduledMagnitude - std::log10(uniformMagnitude), minimumScheduledMagnitude, 7.6);
        hashState = advanceDeterministicImpactHash(hashState);
        const double azimuthRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
        hashState = advanceDeterministicImpactHash(hashState);
        const double distanceMeters =
            std::sqrt(hashToUnitOpenClosedDouble(hashState)) * (0.25 * tectonicSeismicObserverRangeMeters);
        hashState = advanceDeterministicImpactHash(hashState);
        const double strikeRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
        hashState = advanceDeterministicImpactHash(hashState);
        const double hypocenterDepthMeters = 800.0 + 9'000.0 * hashToUnitOpenClosedDouble(hashState);

        const glm::dvec3 radialOffsetAxis = buildPerpendicularStrikeAxis(normalizedObserver, azimuthRadians);
        const double angularDistance = distanceMeters / std::max(planetRadiusMeters, 10'000.0);
        const glm::dvec3 epicenterUnit = glm::normalize(normalizedObserver * std::cos(angularDistance) +
                                                        radialOffsetAxis * std::sin(angularDistance));
        const glm::dvec3 strikeAxisUnit = buildPerpendicularStrikeAxis(epicenterUnit, strikeRadians);
        const LocalCrustalElasticProperties epicenterElastic =
            sampleLocalCrustalElasticProperties(snapshot, relief, epicenterUnit);
        const std::uint64_t eventIdentifier =
            advanceDeterministicImpactHash(hashState ^ static_cast<std::uint64_t>(originTimestamp.wholeSeconds));
        events.push_back(buildTectonicSeismicWaveEvent(eventIdentifier != 0U ? eventIdentifier : 1U, originTimestamp,
                                                       epicenterUnit, strikeAxisUnit, magnitude, hypocenterDepthMeters,
                                                       epicenterElastic, planetRadiusMeters));
    }
    return events;
}

} // namespace derivean::engine::seismicMechanics
