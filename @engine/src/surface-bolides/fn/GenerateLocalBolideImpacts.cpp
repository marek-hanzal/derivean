#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/SampleBolideImpactStream.hpp"
#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-bolides/fn/InternalBolideForecastHelpers.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <tuple>

namespace derivean::engine::surfaceBolides {
namespace {

using namespace simulation::crustalImpacts;

constexpr std::uint64_t localBucketDomainSalt = 0xD1B54A32D192ED03ULL;
constexpr double maximumSafePitchRadians = 89.0 * std::numbers::pi / 180.0;

[[nodiscard]] double integrateExpectedLocalBolideCountForEscapeSpeed(double beginSeconds, double endSeconds,
                                                                     double planetRadiusMeters,
                                                                     double escapeVelocityMetersPerSecond) noexcept {
    return integrateExpectedProjectileImpactCount(localBolideMinimumDiameterMeters, localBolideMaximumDiameterMeters,
                                                  beginSeconds, endSeconds, planetRadiusMeters,
                                                  escapeVelocityMetersPerSecond);
}

} // namespace

namespace detail {

void generateLocalBolideBucket(std::uint64_t effectiveSeed, std::uint64_t bucketIndex,
                               const ExactBolideTimestamp& clampedBegin, const ExactBolideTimestamp& clampedEnd,
                               double planetRadiusMeters, double escapeSpeedSquared,
                               const BolideSpeciesCatalog& speciesCatalog,
                               frameArena::ArenaVector<LocalBolideArrivalEvent>& eventsOut) {
    const std::int64_t bucketStartWholeSeconds = static_cast<std::int64_t>(bucketIndex * localBucketWidthWholeSeconds);
    const double bucketStartApproximate = static_cast<double>(bucketStartWholeSeconds);
    const double escapeVelocityMetersPerSecond = std::sqrt(std::max(escapeSpeedSquared, 0.0));
    const double expectedCount = integrateExpectedLocalBolideCountForEscapeSpeed(
        bucketStartApproximate, bucketStartApproximate + localBolideTimeBucketSeconds, planetRadiusMeters,
        escapeVelocityMetersPerSecond);
    if (!(expectedCount > 0.0)) {
        return;
    }
    std::uint64_t bucketStream =
        advanceDeterministicImpactHash(effectiveSeed ^ (bucketIndex * 0xBF58476D1CE4E5B9ULL) ^ localBucketDomainSalt);
    const std::uint32_t count = sampleDeterministicPoissonCount(expectedCount, bucketStream);
    const ExactBolideTimestamp bucketStartTimestamp{bucketStartWholeSeconds, 0.0};

    for (std::uint32_t localIndex = 0U; localIndex < count; ++localIndex) {
        const BolideBucketEventRandomDraws draws = drawBolideBucketEventRandomDraws(bucketStream);
        const double localOffsetSeconds = std::clamp(draws.uniformTimeFraction * localBolideTimeBucketSeconds, 0.0,
                                                     std::nextafter(localBolideTimeBucketSeconds, 0.0));
        const ExactBolideTimestamp impactTimestamp = advanceBolideTimestamp(bucketStartTimestamp, localOffsetSeconds);
        if (!(impactTimestamp >= clampedBegin && impactTimestamp < clampedEnd)) {
            continue;
        }

        const double impactAngleRadians = sampleShoemakerImpactAngleRadians(draws.uniformAngleSample);
        eventsOut.push_back(LocalBolideArrivalEvent{
            .impactTimestamp = impactTimestamp,
            .impactEvent = sampleBolideImpactEventFromDraws(
                draws, impactTimestamp.approximateTotalSeconds(), 0, 0.0, localBolideMinimumDiameterMeters,
                localBolideMaximumDiameterMeters, escapeSpeedSquared, impactAngleRadians, speciesCatalog),
        });
    }
}

} // namespace detail

double computeImpactorFluxRateFactor(double planetAgeSeconds) noexcept {
    return computeBombardmentChronologyFactor(planetAgeSeconds);
}

double integrateExpectedLocalBolideCount(double beginSeconds, double endSeconds, double planetRadiusMeters) noexcept {
    return integrateExpectedLocalBolideCountForEscapeSpeed(beginSeconds, endSeconds, planetRadiusMeters,
                                                           earthReferenceEscapeVelocityMetersPerSecond);
}

std::vector<LocalBolideArrivalEvent> generateLocalBolideImpactsInInterval(
    std::uint64_t planetSeed, const ExactBolideTimestamp& beginTimestamp, const ExactBolideTimestamp& endTimestamp,
    double planetRadiusMeters, double escapeVelocityMetersPerSecond, const BolideSpeciesCatalog& speciesCatalog) {
    std::vector<LocalBolideArrivalEvent> events;
    if (!(endTimestamp > beginTimestamp) || !(planetRadiusMeters > 0.0)) {
        return events;
    }
    const std::uint64_t effectiveSeed = canonicalizeBombardmentSeed(planetSeed);
    const ExactBolideTimestamp clampedBegin =
        beginTimestamp.wholeSeconds < 0 ? ExactBolideTimestamp{0, 0.0} : beginTimestamp;
    const ExactBolideTimestamp clampedEnd = endTimestamp < clampedBegin ? clampedBegin : endTimestamp;
    const double safeEscape = std::max(escapeVelocityMetersPerSecond, 0.0);
    const double escapeSpeedSquared = safeEscape * safeEscape;
    const std::uint64_t firstBucketIndex =
        static_cast<std::uint64_t>(clampedBegin.wholeSeconds) / detail::localBucketWidthWholeSeconds;

    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto scratchEvents = frameArena::makeArenaVector<LocalBolideArrivalEvent>(scratchArena);

    for (std::uint64_t bucketIndex = firstBucketIndex;; ++bucketIndex) {
        const ExactBolideTimestamp bucketStartTimestamp{
            static_cast<std::int64_t>(bucketIndex * detail::localBucketWidthWholeSeconds), 0.0};
        if (!(bucketStartTimestamp < clampedEnd)) {
            break;
        }
        detail::generateLocalBolideBucket(effectiveSeed, bucketIndex, clampedBegin, clampedEnd, planetRadiusMeters,
                                          escapeSpeedSquared, speciesCatalog, scratchEvents);
    }
    if (scratchEvents.empty()) {
        return events;
    }
    events.assign(scratchEvents.begin(), scratchEvents.end());

    std::ranges::sort(events, [](const LocalBolideArrivalEvent& left, const LocalBolideArrivalEvent& right) noexcept {
        return std::tie(left.impactTimestamp, left.impactEvent.impactDirectionUnit.coordinateX,
                        left.impactEvent.projectileMassKilograms) <
               std::tie(right.impactTimestamp, right.impactEvent.impactDirectionUnit.coordinateX,
                        right.impactEvent.projectileMassKilograms);
    });
    return events;
}

void computeBolideSafeLookoutFraming(const core::Vector3Double& impactDirectionUnit, double impactAngleRadians,
                                     double impactAzimuthRadians, double /*rimRadiusMeters*/,
                                     double /*planetRadiusMeters*/, core::Vector3Double& safeLookoutDirectionUnitOut,
                                     double& recommendedLookoutYawRadiansOut,
                                     double& recommendedLookoutPitchRadiansOut) noexcept {
    const core::Vector3Double normalizedImpact = core::normalizeVector(impactDirectionUnit);
    core::Vector3Double downrangeAxis{};
    core::Vector3Double crossrangeAxis{};
    computeImpactDownrangeAxes(normalizedImpact, impactAzimuthRadians, downrangeAxis, crossrangeAxis);

    // Place the observer directly at ground zero looking dead-on back uprange along the incoming approach ray so the
    // approaching bolide and its glowing wake begin centered on the crosshair and plunge directly toward the player.
    safeLookoutDirectionUnitOut = normalizedImpact;

    core::Vector3Double lookoutEast{};
    core::Vector3Double lookoutNorth{};
    core::computeGeographicEastNorthTangents(safeLookoutDirectionUnitOut, lookoutEast, lookoutNorth);

    const core::Vector3Double uprangeHorizontalUnit = core::scaleVector(downrangeAxis, -1.0);
    const double lookEast = core::computeDotProduct(uprangeHorizontalUnit, lookoutEast);
    const double lookNorth = core::computeDotProduct(uprangeHorizontalUnit, lookoutNorth);
    recommendedLookoutYawRadiansOut = std::atan2(lookEast, lookNorth);
    recommendedLookoutPitchRadiansOut = std::clamp(impactAngleRadians, 0.0, maximumSafePitchRadians);
}

double computePeakShockCraterFloorTemperatureKelvin(const PhysicalBolideImpactEvent& bolide,
                                                    const BolideImpactSurfaceResponse& response,
                                                    const LocalImpactTargetProperties& target) noexcept {
    const double ambientKelvin = std::max(target.surfaceSkinTemperatureKelvin, 120.0);
    const bool atmosphericEntryEvaluated = response.airburstOccurred || response.atmosphericHeatingEnergyJoules > 0.0 ||
                                           response.surfaceImpactSpeedMetersPerSecond > 0.0;
    const double surfaceSpeedMetersPerSecond =
        atmosphericEntryEvaluated ? response.surfaceImpactSpeedMetersPerSecond : bolide.impactSpeedMetersPerSecond;
    if (response.airburstOccurred || surfaceSpeedMetersPerSecond < minimumCrateringSurfaceSpeedMetersPerSecond) {
        return ambientKelvin;
    }
    if (!response.hitSolidCrust) {
        return std::max(ambientKelvin, target.structuralLiquidusTemperatureKelvin + 220.0);
    }
    if (!(response.finalRimDiameterMeters > 0.0)) {
        return ambientKelvin;
    }
    const double verticalSpeedMetersPerSecond =
        surfaceSpeedMetersPerSecond * std::clamp(std::sin(bolide.impactAngleRadians), 0.05, 1.0);
    const double shockIntensity = evaluateCubicSmoothstep(1'800.0, 14'500.0, verticalSpeedMetersPerSecond);
    const double pressureBoost = evaluateCubicSmoothstep(5.0e9, 1.4e11, response.peakShockPressurePascals);
    const double targetFloorBaselineKelvin =
        std::max(ambientKelvin, target.structuralLiquidusTemperatureKelvin + 180.0);
    const double peakTemperatureKelvin = ambientKelvin +
                                         (targetFloorBaselineKelvin - ambientKelvin) * (0.55 + 0.45 * shockIntensity) +
                                         620.0 * (0.50 * shockIntensity + 0.50 * pressureBoost);
    const double minimumPeakTemperatureKelvin = ambientKelvin + 450.0;
    const double maximumPeakTemperatureKelvin =
        std::max(minimumPeakTemperatureKelvin, std::max(2'450.0, ambientKelvin + 900.0));
    return std::clamp(peakTemperatureKelvin, minimumPeakTemperatureKelvin, maximumPeakTemperatureKelvin);
}

std::uint64_t computeBolideEventIdentifier(std::uint64_t planetSeed, const ExactBolideTimestamp& impactTimestamp,
                                           const PhysicalBolideImpactEvent& bolide, bool isMacroStreamEvent) noexcept {
    std::uint64_t hash =
        advanceDeterministicImpactHash(planetSeed ^ (isMacroStreamEvent ? 0xA5A5A5A5ULL : 0x5A5A5A5AULL));
    hash = advanceDeterministicImpactHash(hash ^ static_cast<std::uint64_t>(impactTimestamp.wholeSeconds));
    hash = advanceDeterministicImpactHash(hash ^ std::bit_cast<std::uint64_t>(impactTimestamp.fractionalSeconds));
    hash = advanceDeterministicImpactHash(hash ^ std::bit_cast<std::uint64_t>(bolide.impactDirectionUnit.coordinateX));
    hash = advanceDeterministicImpactHash(hash ^ std::bit_cast<std::uint64_t>(bolide.impactDirectionUnit.coordinateY));
    hash = advanceDeterministicImpactHash(hash ^ std::bit_cast<std::uint64_t>(bolide.projectileMassKilograms));
    return hash != 0U ? hash : 1U;
}

} // namespace derivean::engine::surfaceBolides
