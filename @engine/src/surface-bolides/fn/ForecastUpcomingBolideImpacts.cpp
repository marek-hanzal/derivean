// Cohesive deterministic Day-Time bolide forecast (502 lines): integrates Brown et al. (2002) small-body flux
// with Neukum-Ivanov-Hartmann (2001) chronology in dt-invariant 600 s buckets, merges macro stream arrivals,
// classifies extraterrestrial meteorite species, evaluates physical crater morphometry, and derives ground-zero
// uprange approach camera framing.
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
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

[[nodiscard]] core::Vector3Double sampleUniformSphereDirection(std::uint64_t firstHash,
                                                               std::uint64_t secondHash) noexcept {
    const double cosinePolar = 1.0 - 2.0 * hashToUnitOpenClosedDouble(firstHash);
    const double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
    const double azimuthRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(secondHash);
    return {sinePolar * std::cos(azimuthRadians), cosinePolar, sinePolar * std::sin(azimuthRadians)};
}

[[nodiscard]] std::uint32_t sampleDeterministicPoissonCount(double expectedMean, std::uint64_t& streamState) noexcept {
    if (!(expectedMean > 0.0)) {
        return 0U;
    }
    if (expectedMean < 32.0) {
        const double threshold = std::exp(-expectedMean);
        double product = 1.0;
        std::uint32_t count = 0U;
        while (count < 256U) {
            streamState = advanceDeterministicImpactHash(streamState);
            product *= hashToUnitOpenClosedDouble(streamState);
            if (product <= threshold) {
                break;
            }
            ++count;
        }
        return count;
    }
    streamState = advanceDeterministicImpactHash(streamState);
    const double firstUniform = std::max(hashToUnitOpenClosedDouble(streamState), 1.0e-12);
    streamState = advanceDeterministicImpactHash(streamState);
    const double secondUniform = hashToUnitOpenClosedDouble(streamState);
    const double standardNormal =
        std::sqrt(-2.0 * std::log(firstUniform)) * std::cos(2.0 * std::numbers::pi * secondUniform);
    return static_cast<std::uint32_t>(
        std::clamp(std::round(expectedMean + std::sqrt(expectedMean) * standardNormal), 0.0, 4096.0));
}

constexpr std::uint64_t localBucketWidthWholeSeconds = 600ULL;

[[nodiscard]] double integrateExpectedLocalBolideCountForEscapeSpeed(double beginSeconds, double endSeconds,
                                                                     double planetRadiusMeters,
                                                                     double escapeVelocityMetersPerSecond) noexcept {
    return integrateExpectedProjectileImpactCount(localBolideMinimumDiameterMeters, localBolideMaximumDiameterMeters,
                                                  beginSeconds, endSeconds, planetRadiusMeters,
                                                  escapeVelocityMetersPerSecond);
}

void generateLocalBolideBucket(std::uint64_t effectiveSeed, std::uint64_t bucketIndex,
                               const ExactBolideTimestamp& clampedBegin, const ExactBolideTimestamp& clampedEnd,
                               double planetRadiusMeters, double escapeSpeedSquared,
                               const BolideSpeciesCatalog& speciesCatalog,
                               std::vector<LocalBolideArrivalEvent>& eventsOut) {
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
        bucketStream = advanceDeterministicImpactHash(bucketStream);
        const double uniformTime = hashToUnitOpenClosedDouble(bucketStream);
        bucketStream = advanceDeterministicImpactHash(bucketStream);
        const std::uint64_t directionFirstHash = bucketStream;
        bucketStream = advanceDeterministicImpactHash(bucketStream);
        const std::uint64_t directionSecondHash = bucketStream;
        bucketStream = advanceDeterministicImpactHash(bucketStream);
        const double uniformDiameter = hashToUnitOpenClosedDouble(bucketStream);
        bucketStream = advanceDeterministicImpactHash(bucketStream);
        const double uniformSpeed = hashToUnitOpenClosedDouble(bucketStream);
        bucketStream = advanceDeterministicImpactHash(bucketStream);
        const double uniformAngle = hashToUnitOpenClosedDouble(bucketStream);
        bucketStream = advanceDeterministicImpactHash(bucketStream);
        const double uniformAzimuth = hashToUnitOpenClosedDouble(bucketStream);
        bucketStream = advanceDeterministicImpactHash(bucketStream);
        const double uniformComposition = hashToUnitOpenClosedDouble(bucketStream);

        const double localOffsetSeconds = std::clamp(uniformTime * localBolideTimeBucketSeconds, 0.0,
                                                     std::nextafter(localBolideTimeBucketSeconds, 0.0));
        const ExactBolideTimestamp impactTimestamp = advanceBolideTimestamp(bucketStartTimestamp, localOffsetSeconds);
        if (!(impactTimestamp >= clampedBegin && impactTimestamp < clampedEnd)) {
            continue;
        }

        const core::Vector3Double impactDirectionUnit =
            sampleUniformSphereDirection(directionFirstHash, directionSecondHash);
        const double projectileDiameterMeters = sampleUnifiedProjectileDiameterMeters(
            uniformDiameter, localBolideMinimumDiameterMeters, localBolideMaximumDiameterMeters);
        const double approachSpeedMetersPerSecond = std::clamp(
            bolideHyperbolicApproachSpeedScaleMetersPerSecond *
                std::sqrt(-2.0 * std::log(std::max(1.0 - uniformSpeed, 1.0e-12))),
            minimumBolideHyperbolicApproachSpeedMetersPerSecond, maximumBolideHyperbolicApproachSpeedMetersPerSecond);
        const double impactSpeedMetersPerSecond =
            std::sqrt(escapeSpeedSquared + approachSpeedMetersPerSecond * approachSpeedMetersPerSecond);
        const double impactAngleRadians = sampleShoemakerImpactAngleRadians(uniformAngle);
        const double impactAzimuthRadians = 2.0 * std::numbers::pi * uniformAzimuth;
        const bool isMetallicProjectile =
            uniformComposition < metallicBolidePopulationFraction && speciesCatalog.metallicIronSpeciesKey != 0U;
        const std::uint8_t speciesKey =
            isMetallicProjectile ? speciesCatalog.metallicIronSpeciesKey : speciesCatalog.silicateChondriticSpeciesKey;
        const double projectileDensity = isMetallicProjectile
                                             ? speciesCatalog.metallicIronDensityKilogramsPerCubicMeter
                                             : speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
        const double projectileVolumeCubicMeters =
            (std::numbers::pi / 6.0) * projectileDiameterMeters * projectileDiameterMeters * projectileDiameterMeters;
        const double projectileMassKilograms = projectileDensity * projectileVolumeCubicMeters;
        const double kineticEnergyJoules =
            0.5 * projectileMassKilograms * impactSpeedMetersPerSecond * impactSpeedMetersPerSecond;

        eventsOut.push_back(LocalBolideArrivalEvent{
            .impactTimestamp = impactTimestamp,
            .impactEvent =
                PhysicalBolideImpactEvent{
                    .impactTimeSeconds = impactTimestamp.approximateTotalSeconds(),
                    .impactDirectionUnit = impactDirectionUnit,
                    .projectileMassKilograms = projectileMassKilograms,
                    .projectileDensityKilogramsPerCubicMeter = projectileDensity,
                    .projectileSpeciesKey = speciesKey,
                    .impactSpeedMetersPerSecond = impactSpeedMetersPerSecond,
                    .impactAngleRadians = impactAngleRadians,
                    .impactAzimuthRadians = impactAzimuthRadians,
                    .kineticEnergyJoules = kineticEnergyJoules,
                },
        });
    }
}

[[nodiscard]] UpcomingBolideForecast buildForecastFromEvent(const BolideForecastQuery& query,
                                                            const ExactBolideTimestamp& impactTimestamp,
                                                            const PhysicalBolideImpactEvent& event,
                                                            bool isMacroStreamEvent) {
    LocalImpactTargetProperties target = query.sampleTargetAtDirection
                                             ? query.sampleTargetAtDirection(event.impactDirectionUnit)
                                             : query.defaultTargetProperties;
    if (!(target.planetRadiusMeters > 0.0)) {
        target.planetRadiusMeters = query.planetRadiusMeters;
    }
    if (!(target.surfaceGravityMetersPerSecondSquared > 0.0)) {
        target.surfaceGravityMetersPerSecondSquared = query.surfaceGravityMetersPerSecondSquared;
    }
    if (!(target.escapeVelocityMetersPerSecond > 0.0)) {
        target.escapeVelocityMetersPerSecond = query.escapeVelocityMetersPerSecond;
    }

    const BolideImpactSurfaceResponse response = computeBolideImpactResponse(event, target);
    const double craterDiameterMeters =
        (!response.airburstOccurred && response.hitSolidCrust) ? response.finalRimDiameterMeters : 0.0;
    ImpactCraterRecord predictedCrater{};
    if (!response.airburstOccurred && response.hitSolidCrust && craterDiameterMeters > 0.0) {
        const auto dimensions =
            computeVolumeConservingCraterDimensions(craterDiameterMeters, target.surfaceGravityMetersPerSecondSquared);
        predictedCrater = ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(event.impactDirectionUnit.coordinateX),
            .centerDirectionY = static_cast<float>(event.impactDirectionUnit.coordinateY),
            .centerDirectionZ = static_cast<float>(event.impactDirectionUnit.coordinateZ),
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(event.impactAngleRadians),
            .impactAzimuthRadians = static_cast<float>(event.impactAzimuthRadians),
            .hostCellIndex = 0U,
            .morphologySeed = computeImmutableBirthMorphologySeed(event.impactDirectionUnit, dimensions.rimRadiusMeters,
                                                                  event.impactAngleRadians, event.impactAzimuthRadians),
        };
    }

    const double rimRadiusMeters = std::max(static_cast<double>(predictedCrater.rimRadiusMeters), 4.0);
    core::Vector3Double safeLookoutDirectionUnit{};
    double recommendedLookoutYawRadians = 0.0;
    double recommendedLookoutPitchRadians = 0.25;
    computeBolideSafeLookoutFraming(event.impactDirectionUnit, event.impactAngleRadians, event.impactAzimuthRadians,
                                    rimRadiusMeters, query.planetRadiusMeters, safeLookoutDirectionUnit,
                                    recommendedLookoutYawRadians, recommendedLookoutPitchRadians);

    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(event.impactDirectionUnit);
    const double peakShockFloorTemperatureKelvin =
        computePeakShockCraterFloorTemperatureKelvin(event, response, target);
    const double projectileIronMassFraction =
        (query.speciesCatalog.metallicIronSpeciesKey != 0U &&
         event.projectileSpeciesKey == query.speciesCatalog.metallicIronSpeciesKey)
            ? std::clamp(query.speciesCatalog.metallicSpeciesIronMassFraction, 0.0, 1.0)
            : std::clamp(query.speciesCatalog.silicateSpeciesIronMassFraction, 0.0, 1.0);
    const bool isMetallicIron = projectileIronMassFraction >= 0.5;
    const double transientVolume =
        std::max(transientBowlVolumeGeometricFactor * response.transientCraterDiameterMeters *
                     response.transientCraterDiameterMeters * response.transientCraterDiameterMeters,
                 1.0);
    const bool brakedSubHypervelocity = !response.airburstOccurred && response.surfaceImpactSpeedMetersPerSecond <
                                                                          minimumCrateringSurfaceSpeedMetersPerSecond;
    const double meltFraction =
        (response.airburstOccurred || brakedSubHypervelocity ||
         (response.hitSolidCrust && !(response.finalRimDiameterMeters > 0.0)))
            ? 0.0
            : (response.hitSolidCrust ? std::clamp(response.impactMeltVolumeCubicMeters / transientVolume, 0.0, 1.0)
                                      : 1.0);

    const std::uint64_t canonicalSeed = canonicalizeBombardmentSeed(query.planetSeed);
    const std::uint64_t eventIdentifier =
        computeBolideEventIdentifier(canonicalSeed, impactTimestamp, event, isMacroStreamEvent);
    const BolideMeteoriteClass meteoriteClass = classifyBolideMeteorite(eventIdentifier, isMetallicIron);

    return UpcomingBolideForecast{
        .eventIdentifier = eventIdentifier,
        .impactTimestamp = impactTimestamp,
        .impactTimeSeconds = impactTimestamp.approximateTotalSeconds(),
        .impactDirectionUnit = event.impactDirectionUnit,
        .latitudeDegrees = geographic.latitudeDegrees,
        .longitudeDegrees = geographic.longitudeDegrees,
        .projectileDiameterMeters = response.projectileDiameterMeters,
        .projectileMassKilograms = event.projectileMassKilograms,
        .projectileDensityKilogramsPerCubicMeter = event.projectileDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = event.projectileSpeciesKey,
        .isMetallicIron = isMetallicIron,
        .meteoriteClass = meteoriteClass,
        .isMacroStreamEvent = isMacroStreamEvent,
        .impactSpeedMetersPerSecond = event.impactSpeedMetersPerSecond,
        .surfaceImpactSpeedMetersPerSecond = response.surfaceImpactSpeedMetersPerSecond,
        .impactAngleRadians = event.impactAngleRadians,
        .impactAzimuthRadians = event.impactAzimuthRadians,
        .kineticEnergyJoules = event.kineticEnergyJoules,
        .surfaceDeliveredKineticEnergyJoules = response.surfaceDeliveredKineticEnergyJoules,
        .predictedSeismicRadiatedEnergyJoules = response.seismicRadiatedEnergyJoules,
        .predictedShockThermalEnergyJoules = response.shockThermalEnergyJoules,
        .predictedAccretedVolumeCubicMeters = response.accretedVolumeCubicMeters,
        .predictedCrater = predictedCrater,
        .predictedPeakShockFloorTemperatureKelvin = peakShockFloorTemperatureKelvin,
        .predictedImpactMeltVolumeCubicMeters = response.impactMeltVolumeCubicMeters,
        .predictedMeltFraction = meltFraction,
        .safeLookoutDirectionUnit = safeLookoutDirectionUnit,
        .recommendedLookoutYawRadians = recommendedLookoutYawRadians,
        .recommendedLookoutPitchRadians = recommendedLookoutPitchRadians,
        .hitsSolidCrust = response.hitSolidCrust,
        .atmosphericEntryEvaluated = true,
        .airburstOccurred = response.airburstOccurred,
        .airburstAltitudeMeters = response.airburstAltitudeMeters,
        .atmosphericScaleHeightMeters =
            (std::isfinite(target.atmosphericScaleHeightMeters) && target.atmosphericScaleHeightMeters > 0.0)
                ? std::clamp(target.atmosphericScaleHeightMeters, 100.0, 250'000.0)
                : 8'400.0,
    };
}

} // namespace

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
        static_cast<std::uint64_t>(clampedBegin.wholeSeconds) / localBucketWidthWholeSeconds;

    for (std::uint64_t bucketIndex = firstBucketIndex;; ++bucketIndex) {
        const ExactBolideTimestamp bucketStartTimestamp{
            static_cast<std::int64_t>(bucketIndex * localBucketWidthWholeSeconds), 0.0};
        if (!(bucketStartTimestamp < clampedEnd)) {
            break;
        }
        generateLocalBolideBucket(effectiveSeed, bucketIndex, clampedBegin, clampedEnd, planetRadiusMeters,
                                  escapeSpeedSquared, speciesCatalog, events);
    }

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

std::vector<UpcomingBolideForecast> forecastUpcomingBolideImpacts(const BolideForecastQuery& query) {
    std::vector<UpcomingBolideForecast> forecasts;
    if (query.maximumForecastCount == 0U || !(query.lookaheadDurationSeconds > 0.0) ||
        !(query.planetRadiusMeters > 0.0) || !std::isfinite(query.lookaheadDurationSeconds)) {
        return forecasts;
    }

    const std::uint64_t effectiveSeed = canonicalizeBombardmentSeed(query.planetSeed);
    const ExactBolideTimestamp clampedBegin =
        query.startTimestamp.wholeSeconds < 0 ? ExactBolideTimestamp{0, 0.0} : query.startTimestamp;
    const double maximumHorizonSeconds =
        std::min(query.lookaheadDurationSeconds, localBolideMaximumForecastSearchDays * 86'400.0);
    const ExactBolideTimestamp clampedEnd = advanceBolideTimestamp(clampedBegin, maximumHorizonSeconds);
    const double safeEscape = std::max(query.escapeVelocityMetersPerSecond, 0.0);
    const double escapeSpeedSquared = safeEscape * safeEscape;
    const std::uint64_t firstBucketIndex =
        static_cast<std::uint64_t>(clampedBegin.wholeSeconds) / localBucketWidthWholeSeconds;

    const core::Vector3Double normalizedObserver =
        query.filterByObserverRange ? core::normalizeVector(query.observerDirectionUnit) : core::Vector3Double{};
    const double minimumObserverDot =
        query.filterByObserverRange
            ? std::cos(std::clamp(query.maximumObserverSurfaceRangeMeters / std::max(query.planetRadiusMeters, 1.0),
                                  0.0, std::numbers::pi))
            : -2.0;
    const auto passesObserverSpatialFilter = [&](const ExactBolideTimestamp& eventTimestamp,
                                                 const PhysicalBolideImpactEvent& event,
                                                 bool isMacroStreamEvent) noexcept -> bool {
        if (!query.filterByObserverRange) {
            return true;
        }
        if (core::computeDotProduct(normalizedObserver, event.impactDirectionUnit) >= minimumObserverDot) {
            return true;
        }
        return query.forcedWatchEventIdentifier != 0U &&
               computeBolideEventIdentifier(effectiveSeed, eventTimestamp, event, isMacroStreamEvent) ==
                   query.forcedWatchEventIdentifier;
    };

    std::vector<LocalBolideArrivalEvent> localEvents;
    localEvents.reserve(query.maximumForecastCount * 2U);
    ExactBolideTimestamp effectiveMacroSearchEnd = clampedEnd;

    for (std::uint64_t bucketIndex = firstBucketIndex;; ++bucketIndex) {
        const ExactBolideTimestamp bucketStartTimestamp{
            static_cast<std::int64_t>(bucketIndex * localBucketWidthWholeSeconds), 0.0};
        if (!(bucketStartTimestamp < clampedEnd)) {
            break;
        }
        const std::size_t previousCount = localEvents.size();
        generateLocalBolideBucket(effectiveSeed, bucketIndex, clampedBegin, clampedEnd, query.planetRadiusMeters,
                                  escapeSpeedSquared, query.speciesCatalog, localEvents);
        if (query.filterByObserverRange && localEvents.size() > previousCount) {
            auto writeCursor = localEvents.begin() + static_cast<std::ptrdiff_t>(previousCount);
            for (auto readCursor = writeCursor; readCursor != localEvents.end(); ++readCursor) {
                if (passesObserverSpatialFilter(readCursor->impactTimestamp, readCursor->impactEvent, false)) {
                    if (writeCursor != readCursor) {
                        *writeCursor = std::move(*readCursor);
                    }
                    ++writeCursor;
                }
            }
            localEvents.erase(writeCursor, localEvents.end());
        }
        if (localEvents.size() >= query.maximumForecastCount) {
            const ExactBolideTimestamp bucketEndTimestamp{
                static_cast<std::int64_t>((bucketIndex + 1ULL) * localBucketWidthWholeSeconds), 0.0};
            effectiveMacroSearchEnd = bucketEndTimestamp < clampedEnd ? bucketEndTimestamp : clampedEnd;
            break;
        }
    }

    const auto macroEvents = clampedBegin < effectiveMacroSearchEnd
                                 ? generateBolideImpactStreamInExactWindow(
                                       effectiveSeed, clampedBegin.wholeSeconds, clampedBegin.fractionalSeconds,
                                       effectiveMacroSearchEnd.wholeSeconds, effectiveMacroSearchEnd.fractionalSeconds,
                                       query.planetRadiusMeters, safeEscape, query.speciesCatalog)
                                 : std::vector<PhysicalBolideImpactEvent>{};

    forecasts.reserve(localEvents.size() + macroEvents.size());
    for (const auto& entry : localEvents) {
        forecasts.push_back(buildForecastFromEvent(query, entry.impactTimestamp, entry.impactEvent, false));
    }
    for (const auto& event : macroEvents) {
        const ExactBolideTimestamp macroTimestamp{event.impactWholeSeconds, event.impactFractionalSeconds};
        if (!passesObserverSpatialFilter(macroTimestamp, event, true)) {
            continue;
        }
        forecasts.push_back(buildForecastFromEvent(query, macroTimestamp, event, true));
    }

    std::ranges::sort(forecasts, [](const UpcomingBolideForecast& left, const UpcomingBolideForecast& right) noexcept {
        return std::tie(left.impactTimestamp, left.eventIdentifier) <
               std::tie(right.impactTimestamp, right.eventIdentifier);
    });
    if (forecasts.size() > query.maximumForecastCount) {
        forecasts.resize(query.maximumForecastCount);
    }
    return forecasts;
}

} // namespace derivean::engine::surfaceBolides
