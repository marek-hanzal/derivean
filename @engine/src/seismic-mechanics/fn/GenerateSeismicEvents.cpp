// Cohesive observer-independent seismic event generator (460 lines): evaluates world-fixed Voronoi cells within
// the horizon using Kostrov (1974), Wells & Coppersmith (1994), exact truncated Gutenberg-Richter, and fault forecasts.
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>
#include <unordered_set>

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

[[nodiscard]] std::vector<std::uint32_t> collectHorizonVoronoiCellIndices(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const glm::dvec3& normalizedObserver,
    double safePlanetRadiusMeters, double characteristicCellSpacingMeters) {
    std::vector<std::uint32_t> result;
    if (grid.totalCellCount == 0U || grid.cellDirections.size() < grid.totalCellCount) {
        return result;
    }
    const double searchRadiusMeters = tectonicSeismicObserverRangeMeters + 1.5 * characteristicCellSpacingMeters;
    const double searchAngleRadians = std::min(searchRadiusMeters / safePlanetRadiusMeters, std::numbers::pi);
    const double minimumDotProduct = std::cos(searchAngleRadians);
    const std::uint32_t seedCellIndex = world::voronoiSphere::locateVoronoiCell(
        grid, {normalizedObserver.x, normalizedObserver.y, normalizedObserver.z});

    std::unordered_set<std::uint32_t> visited;
    visited.reserve(128U);
    result.reserve(128U);
    visited.insert(seedCellIndex);
    result.push_back(seedCellIndex);

    for (std::size_t queueIndex = 0U; queueIndex < result.size(); ++queueIndex) {
        const std::uint32_t currentCell = result[queueIndex];
        const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[currentCell][slot];
            if (neighborIndex >= grid.totalCellCount || visited.contains(neighborIndex)) {
                continue;
            }
            const auto& direction = grid.cellDirections[neighborIndex];
            const double dotProduct = direction.coordinateX * normalizedObserver.x +
                                      direction.coordinateY * normalizedObserver.y +
                                      direction.coordinateZ * normalizedObserver.z;
            if (dotProduct >= minimumDotProduct) {
                visited.insert(neighborIndex);
                result.push_back(neighborIndex);
            }
        }
    }
    std::sort(result.begin(), result.end());
    return result;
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

double computeKostrovCellMomentRateNewtonMetersPerSecond(double shearModulusPascals, double cellAreaSquareMeters,
                                                         double seismogenicThicknessMeters,
                                                         double strainRateInvariantPerSecond,
                                                         double plasticDamage) noexcept {
    const double brittleCouplingFraction = 0.25 + 0.75 * std::clamp(plasticDamage, 0.0, 1.0);
    const double cellVolumeCubicMeters =
        std::max(cellAreaSquareMeters, 0.0) * std::max(seismogenicThicknessMeters, 0.0);
    return 2.0 * std::max(shearModulusPascals, 0.0) * cellVolumeCubicMeters *
           std::max(strainRateInvariantPerSecond, 0.0) * brittleCouplingFraction;
}

double computeTruncatedGutenbergRichterMeanMomentNewtonMeters(double minimumMomentMagnitude,
                                                              double minimumUniformTailProbability,
                                                              double gutenbergRichterSlopeValue) noexcept {
    const double safeSlopeValue = std::max(gutenbergRichterSlopeValue, 0.1);
    const double inverseBeta = kanamoriInverseMagnitudeScaleFactor / safeSlopeValue;
    const double safeTailProbability = std::clamp(minimumUniformTailProbability, 1.0e-12, 0.5);
    const double normalization = std::max(1.0 - safeTailProbability, 1.0e-12);
    const double minimumEventMoment = computeSeismicMomentFromMagnitude(minimumMomentMagnitude);
    double integralContribution = 0.0;
    if (std::abs(inverseBeta - 1.0) < 1.0e-9) {
        integralContribution = -std::log(safeTailProbability);
    } else {
        const double exponent = 1.0 - inverseBeta;
        integralContribution = (1.0 - std::pow(safeTailProbability, exponent)) / exponent;
    }
    return minimumEventMoment * (integralContribution / normalization);
}

SeismicWaveEvent buildSeismicWaveFromBolideImpact(const surfaceBolides::UpcomingBolideForecast& forecast,
                                                  const LocalCrustalElasticProperties& elasticProperties,
                                                  double planetRadiusMeters,
                                                  double surfaceGravityMetersPerSecondSquared) noexcept {
    const glm::dvec3 epicenterUnit =
        glm::normalize(glm::dvec3{forecast.impactDirectionUnit.coordinateX, forecast.impactDirectionUnit.coordinateY,
                                  forecast.impactDirectionUnit.coordinateZ});
    const double effectiveSurfaceKineticEnergyJoules =
        forecast.airburstOccurred
            ? 0.0
            : (forecast.atmosphericEntryEvaluated ? std::max(forecast.surfaceDeliveredKineticEnergyJoules, 0.0)
                                                  : (forecast.surfaceDeliveredKineticEnergyJoules > 0.0
                                                         ? forecast.surfaceDeliveredKineticEnergyJoules
                                                         : std::max(forecast.kineticEnergyJoules, 0.0)));
    const double radiatedEnergyJoules =
        forecast.atmosphericEntryEvaluated
            ? std::max(forecast.predictedSeismicRadiatedEnergyJoules, 0.0)
            : (forecast.predictedSeismicRadiatedEnergyJoules > 0.0
                   ? forecast.predictedSeismicRadiatedEnergyJoules
                   : (bolideSeismicEfficiencyFactor * std::max(effectiveSurfaceKineticEnergyJoules, 1.0)));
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
    // Wells & Coppersmith (1994, BSSA 84, Table 2A, All slip types) empirical subsurface rupture length & width:
    // log10(RLD_km) = -2.44 + 0.59 * Mw, log10(RW_km) = -1.01 + 0.32 * Mw (capped by seismogenic width <= 25 km).
    const double faultLengthMeters =
        std::clamp(1000.0 * std::pow(10.0, -2.44 + 0.59 * clampedMagnitude), 30.0, 250'000.0);
    const double wellsCoppersmithWidthMeters = 1000.0 * std::pow(10.0, -1.01 + 0.32 * clampedMagnitude);
    const double faultWidthMeters =
        std::clamp(std::min(wellsCoppersmithWidthMeters, faultLengthMeters), 20.0, 25'000.0);
    const double averageSlipMeters =
        elasticProperties.shearModulusPascals > 1.0
            ? (seismicMomentNewtonMeters /
               std::max(elasticProperties.shearModulusPascals * faultLengthMeters * faultWidthMeters, 1.0))
            : 0.0;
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
        relief->planetaryCells->grid == nullptr || snapshot == nullptr || snapshot->columns() == nullptr) {
        return events;
    }

    const auto& planetary = *relief->planetaryCells;
    const auto& surfaceGrid = *planetary.grid;
    if (surfaceGrid.totalCellCount == 0U) {
        return events;
    }
    const double safePlanetRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    const double observerLength = glm::length(observerDirectionUnit);
    const glm::dvec3 normalizedObserver = (std::isfinite(observerLength) && observerLength > 1.0e-9)
                                              ? (observerDirectionUnit / observerLength)
                                              : glm::dvec3{0.0, 1.0, 0.0};
    const double characteristicCellSpacingMeters =
        safePlanetRadiusMeters *
        std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(std::max(surfaceGrid.totalCellCount, 1U)));

    const std::vector<std::uint32_t> horizonCells = collectHorizonVoronoiCellIndices(
        surfaceGrid, normalizedObserver, safePlanetRadiusMeters, characteristicCellSpacingMeters);
    if (horizonCells.empty()) {
        return events;
    }

    const double meanEventMomentNewtonMeters = computeTruncatedGutenbergRichterMeanMomentNewtonMeters(
        minimumScheduledTectonicMomentMagnitude, minimumMagnitudeUniformTailProbability,
        gutenbergRichterDefaultSlopeValue);
    const std::uint64_t firstBucket = static_cast<std::uint64_t>(std::max<std::int64_t>(windowStart.wholeSeconds, 0)) /
                                      tectonicBucketWidthWholeSeconds;
    const std::uint64_t lastBucket =
        static_cast<std::uint64_t>(std::max<std::int64_t>(windowEnd.wholeSeconds, 0)) / tectonicBucketWidthWholeSeconds;

    for (const std::uint32_t cellIndex : horizonCells) {
        const LocalCrustalElasticProperties cellElastic =
            sampleCrustalElasticPropertiesForCell(snapshot, relief, cellIndex);
        if (!(cellElastic.strainRateInvariantPerSecond > minimumSeismicStrainRatePerSecond)) {
            continue;
        }
        const double cellAreaSquareMeters =
            (cellIndex < surfaceGrid.cellSolidAnglesSteradians.size() &&
             surfaceGrid.cellSolidAnglesSteradians[cellIndex] > 0.0)
                ? (safePlanetRadiusMeters * safePlanetRadiusMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex])
                : ((4.0 * std::numbers::pi * safePlanetRadiusMeters * safePlanetRadiusMeters) /
                   static_cast<double>(surfaceGrid.totalCellCount));
        const double momentRateNewtonMetersPerSecond = computeKostrovCellMomentRateNewtonMetersPerSecond(
            cellElastic.shearModulusPascals, cellAreaSquareMeters, seismogenicBrittleCrustThicknessMeters,
            cellElastic.strainRateInvariantPerSecond, cellElastic.plasticDamage);
        const double expectedEventsPerBucket = (momentRateNewtonMetersPerSecond * tectonicSeismicTimeBucketSeconds) /
                                               std::max(meanEventMomentNewtonMeters, 1.0);
        if (!(expectedEventsPerBucket > 1.0e-12)) {
            continue;
        }
        const double clampedLambda = std::min(expectedEventsPerBucket, 8.0);

        const auto& rawCenterDirection = surfaceGrid.cellDirections[cellIndex];
        const glm::dvec3 cellCenterUnit = glm::normalize(
            glm::dvec3{rawCenterDirection.coordinateX, rawCenterDirection.coordinateY, rawCenterDirection.coordinateZ});
        const double cellCharacteristicRadiusMeters = std::sqrt(cellAreaSquareMeters / std::numbers::pi);
        const double maximumEpicenterOffsetMeters =
            std::min(0.45 * cellCharacteristicRadiusMeters, 0.45 * tectonicSeismicObserverRangeMeters);
        const double effectiveHorizonMeters =
            std::max(tectonicSeismicObserverRangeMeters, 0.75 * cellCharacteristicRadiusMeters);

        for (std::uint64_t bucketIndex = firstBucket; bucketIndex <= lastBucket; ++bucketIndex) {
            // Strictly world-fixed deterministic hash: ZERO dependence on observer cell or camera position.
            const std::uint64_t bucketSeed = advanceDeterministicImpactHash(
                planetSeed ^ (bucketIndex * 0x9E3779B97F4A7C15ULL) ^
                (static_cast<std::uint64_t>(cellIndex) * 0xBF58476D1CE4E5B9ULL) ^ tectonicSeismicDomainSalt);
            const double countRoll = hashToUnitOpenClosedDouble(bucketSeed);
            // Exact Poisson(lambda) multi-event draw (k in [0, 8]) so high-rate fault zones never clip at 1 event/min.
            constexpr std::uint32_t maximumEventsPerBucket = 8U;
            double termProbability = std::exp(-clampedLambda);
            double cumulativeProbability = termProbability;
            std::uint32_t eventCount = 0U;
            while (countRoll >= cumulativeProbability && eventCount < maximumEventsPerBucket) {
                ++eventCount;
                termProbability *= clampedLambda / static_cast<double>(eventCount);
                cumulativeProbability += termProbability;
            }
            for (std::uint32_t eventIndex = 0U; eventIndex < eventCount; ++eventIndex) {
                std::uint64_t hashState = advanceDeterministicImpactHash(
                    bucketSeed ^ (static_cast<std::uint64_t>(eventIndex + 1U) * 0x94D049BB133111EBULL));
                const double offsetSeconds = hashToUnitOpenClosedDouble(hashState) * tectonicSeismicTimeBucketSeconds;
                const surfaceBolides::ExactBolideTimestamp originTimestamp = surfaceBolides::advanceBolideTimestamp(
                    surfaceBolides::ExactBolideTimestamp{
                        static_cast<std::int64_t>(bucketIndex * tectonicBucketWidthWholeSeconds), 0.0},
                    offsetSeconds);
                if (!(originTimestamp >= windowStart && originTimestamp < windowEnd)) {
                    continue;
                }

                // Exact continuous truncated Gutenberg-Richter inverse CDF across [M_min, M_max] (Mw = 7.6 reachable).
                hashState = advanceDeterministicImpactHash(hashState);
                const double uniformMagnitude =
                    minimumMagnitudeUniformTailProbability +
                    hashToUnitOpenClosedDouble(hashState) * (1.0 - minimumMagnitudeUniformTailProbability);
                const double magnitude =
                    std::clamp(minimumScheduledTectonicMomentMagnitude -
                                   std::log10(uniformMagnitude) / gutenbergRichterDefaultSlopeValue,
                               minimumScheduledTectonicMomentMagnitude, maximumScheduledTectonicMomentMagnitude);
                hashState = advanceDeterministicImpactHash(hashState);
                const double azimuthRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
                hashState = advanceDeterministicImpactHash(hashState);
                const double offsetDistanceMeters =
                    std::sqrt(hashToUnitOpenClosedDouble(hashState)) * maximumEpicenterOffsetMeters;
                hashState = advanceDeterministicImpactHash(hashState);
                const double strikeRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
                hashState = advanceDeterministicImpactHash(hashState);
                const double hypocenterDepthMeters = 800.0 + 9'000.0 * hashToUnitOpenClosedDouble(hashState);

                const glm::dvec3 radialOffsetAxis = buildPerpendicularStrikeAxis(cellCenterUnit, azimuthRadians);
                const double angularDistance = offsetDistanceMeters / safePlanetRadiusMeters;
                const glm::dvec3 epicenterUnit = glm::normalize(cellCenterUnit * std::cos(angularDistance) +
                                                                radialOffsetAxis * std::sin(angularDistance));
                const double distanceFromObserverMeters =
                    safePlanetRadiusMeters *
                    std::acos(std::clamp(glm::dot(epicenterUnit, normalizedObserver), -1.0, 1.0));
                if (distanceFromObserverMeters > effectiveHorizonMeters) {
                    continue;
                }

                const glm::dvec3 strikeAxisUnit = buildPerpendicularStrikeAxis(epicenterUnit, strikeRadians);
                const std::uint64_t eventIdentifier = advanceDeterministicImpactHash(
                    hashState ^ static_cast<std::uint64_t>(originTimestamp.wholeSeconds) ^
                    (static_cast<std::uint64_t>(eventIndex) * 0x517CC1B727220A95ULL));
                SeismicWaveEvent wave = buildTectonicSeismicWaveEvent(
                    eventIdentifier != 0U ? eventIdentifier : 1U, originTimestamp, epicenterUnit, strikeAxisUnit,
                    magnitude, hypocenterDepthMeters, cellElastic, safePlanetRadiusMeters);
                wave.sourceSurfaceCellIndex = cellIndex;
                wave.hasSourceSurfaceCellIndex = true;
                events.push_back(wave);
            }
        }
    }

    std::sort(events.begin(), events.end(), [](const SeismicWaveEvent& left, const SeismicWaveEvent& right) noexcept {
        if (left.originTimestamp != right.originTimestamp) {
            return left.originTimestamp < right.originTimestamp;
        }
        return left.eventIdentifier < right.eventIdentifier;
    });
    return events;
}

ActiveFaultForecast findNearestActiveFaultAndNaturalQuakeForecast(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* relief, std::uint64_t planetSeed,
    double planetRadiusMeters, const glm::dvec3& referenceDirectionUnit,
    const surfaceBolides::ExactBolideTimestamp& currentTimestamp, double maximumLookaheadSeconds) noexcept {
    ActiveFaultForecast forecast{};
    if (relief == nullptr || relief->planetaryCells == nullptr || relief->planetaryCells->grid == nullptr ||
        snapshot == nullptr || snapshot->columns() == nullptr) {
        return forecast;
    }
    const auto& surfaceGrid = *relief->planetaryCells->grid;
    const auto& columns = *snapshot->columns();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || columns.strainRatePerSecond.size() != cellCount) {
        return forecast;
    }
    const double safeRadius = std::max(planetRadiusMeters, 10'000.0);
    const double directionLength = glm::length(referenceDirectionUnit);
    const glm::dvec3 normalizedReference = (std::isfinite(directionLength) && directionLength > 1.0e-9)
                                               ? (referenceDirectionUnit / directionLength)
                                               : glm::dvec3{0.0, 1.0, 0.0};

    // Locate the nearest active brittle fault cell (preferring cells with significant strain rate & shear damage).
    double bestDistanceMeters = std::numeric_limits<double>::infinity();
    std::uint32_t bestCellIndex = 0U;
    double bestStrainRate = 0.0;
    double bestDamage = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double strainRate = std::isfinite(columns.strainRatePerSecond[cellIndex])
                                      ? std::max(0.0, columns.strainRatePerSecond[cellIndex])
                                      : 0.0;
        const double damage =
            (cellIndex < columns.brittleDamage.size() && std::isfinite(columns.brittleDamage[cellIndex]))
                ? std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0)
                : 0.0;
        if (!(strainRate > minimumSeismicStrainRatePerSecond) || damage < 0.05) {
            continue;
        }
        const auto& rawDirection = surfaceGrid.cellDirections[cellIndex];
        const double dot = std::clamp(rawDirection.coordinateX * normalizedReference.x +
                                          rawDirection.coordinateY * normalizedReference.y +
                                          rawDirection.coordinateZ * normalizedReference.z,
                                      -1.0, 1.0);
        const double distanceMeters = safeRadius * std::acos(dot);
        if (distanceMeters < bestDistanceMeters) {
            bestDistanceMeters = distanceMeters;
            bestCellIndex = cellIndex;
            bestStrainRate = strainRate;
            bestDamage = damage;
        }
    }
    if (!std::isfinite(bestDistanceMeters)) {
        return forecast;
    }
    const auto& faultRawDirection = surfaceGrid.cellDirections[bestCellIndex];
    const glm::dvec3 faultUnit = glm::normalize(
        glm::dvec3{faultRawDirection.coordinateX, faultRawDirection.coordinateY, faultRawDirection.coordinateZ});
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({faultUnit.x, faultUnit.y, faultUnit.z});
    forecast.foundActiveFault = true;
    forecast.surfaceCellIndex = bestCellIndex;
    forecast.unitDirection = faultUnit;
    forecast.latitudeDegrees = geographic.latitudeDegrees;
    forecast.longitudeDegrees = geographic.longitudeDegrees;
    forecast.greatCircleDistanceMeters = bestDistanceMeters;
    forecast.strainRatePerSecond = bestStrainRate;
    forecast.plasticDamage = bestDamage;

    const double clampedLookahead = std::clamp(maximumLookaheadSeconds, 60.0, 86'400.0);
    const surfaceBolides::ExactBolideTimestamp searchEnd =
        surfaceBolides::advanceBolideTimestamp(currentTimestamp, clampedLookahead);
    const auto upcomingEvents = generateTectonicSeismicEventsInInterval(planetSeed, currentTimestamp, searchEnd,
                                                                        snapshot, relief, faultUnit, safeRadius);
    if (!upcomingEvents.empty()) {
        const auto& nextEvent = upcomingEvents.front();
        forecast.hasUpcomingNaturalQuake = true;
        forecast.nextNaturalQuakeTimestamp = nextEvent.originTimestamp;
        forecast.nextNaturalQuakeEtaSeconds = std::max(
            0.0, surfaceBolides::bolideTimestampDifferenceSeconds(nextEvent.originTimestamp, currentTimestamp));
        forecast.nextNaturalQuakeMomentMagnitude = nextEvent.momentMagnitude;
    }
    return forecast;
}

} // namespace derivean::engine::seismicMechanics
