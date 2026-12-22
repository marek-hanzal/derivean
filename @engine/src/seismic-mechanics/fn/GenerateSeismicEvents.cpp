#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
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

std::vector<SeismicWaveEvent> generateTectonicSeismicEventsInInterval(
    std::uint64_t planetSeed, const liveSurfaceTime::ExactLiveSurfaceTimestamp& windowStart,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& windowEnd, const planetRun::Snapshot* snapshot,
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
            const std::uint64_t bucketSeed = advanceDeterministicImpactHash(
                planetSeed ^ (bucketIndex * 0x9E3779B97F4A7C15ULL) ^
                (static_cast<std::uint64_t>(cellIndex) * 0xBF58476D1CE4E5B9ULL) ^ tectonicSeismicDomainSalt);
            const double countRoll = hashToUnitOpenClosedDouble(bucketSeed);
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
                const liveSurfaceTime::ExactLiveSurfaceTimestamp originTimestamp =
                    liveSurfaceTime::advanceLiveSurfaceTimestamp(
                        liveSurfaceTime::ExactLiveSurfaceTimestamp{
                            static_cast<std::int64_t>(bucketIndex * tectonicBucketWidthWholeSeconds), 0.0},
                        offsetSeconds);
                if (!(originTimestamp >= windowStart && originTimestamp < windowEnd)) {
                    continue;
                }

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

} // namespace derivean::engine::seismicMechanics
