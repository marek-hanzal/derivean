// Cohesive deterministic macro bolide stream generator (~291 lines): resolves EOS projectile species composition and
// enumerates dt-invariant Poisson arrivals in exact 788,940,000,000 s (25 kyr) integer buckets so both Deep-Time and
// Day-Time share sub-millisecond query-independent arrival timestamps across 0..4.568 Gyr.
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <tuple>

namespace derivean::simulation::crustalImpacts {
namespace {

constexpr std::uint64_t bucketDomainMixingConstant = 0xA24BAED4963EE407ULL;
constexpr std::int64_t bolideFluxTimeBucketWholeSeconds = 25'000LL * chronology::secondsPerJulianYear;

[[nodiscard]] bool isTimestampBefore(std::int64_t leftWhole, double leftFractional, std::int64_t rightWhole,
                                     double rightFractional) noexcept {
    return leftWhole < rightWhole || (leftWhole == rightWhole && leftFractional < rightFractional);
}

[[nodiscard]] bool isTimestampAtOrAfter(std::int64_t leftWhole, double leftFractional, std::int64_t rightWhole,
                                        double rightFractional) noexcept {
    return !isTimestampBefore(leftWhole, leftFractional, rightWhole, rightFractional);
}

[[nodiscard]] core::Vector3Double sampleUniformSphereDirection(std::uint64_t hashFirst,
                                                               std::uint64_t hashSecond) noexcept {
    const double cosinePolar = 1.0 - 2.0 * hashToUnitOpenClosedDouble(hashFirst);
    const double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
    const double azimuthRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashSecond);
    return {sinePolar * std::cos(azimuthRadians), cosinePolar, sinePolar * std::sin(azimuthRadians)};
}

// Seeded stochastic Poisson count draw (Knuth exact for mean < 32, Box-Muller normal for larger means).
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
    const double uniformFirst = std::max(hashToUnitOpenClosedDouble(streamState), 1.0e-12);
    streamState = advanceDeterministicImpactHash(streamState);
    const double uniformSecond = hashToUnitOpenClosedDouble(streamState);
    const double standardNormal =
        std::sqrt(-2.0 * std::log(uniformFirst)) * std::cos(2.0 * std::numbers::pi * uniformSecond);
    const double sampled = std::round(expectedMean + std::sqrt(expectedMean) * standardNormal);
    return static_cast<std::uint32_t>(std::clamp(sampled, 0.0, 4096.0));
}

} // namespace

BolideSpeciesCatalog resolveBolideSpeciesCatalog(std::span<const thermodynamics::ComponentLaw> laws) noexcept {
    BolideSpeciesCatalog catalog{};
    double bestPrimitiveSilicateDensity = 0.0;
    double bestFallbackSilicateDistance = 1.0e30;
    double highestMetallicDensity = 0.0;

    for (const auto& law : laws) {
        const auto& equation = law.equationOfState;
        if (equation.component == 0U || equation.component > 255U ||
            equation.volatileCondensationTemperatureKelvin > 0.0) {
            continue;
        }
        const double density = std::max(equation.referenceDensityKilogramsPerCubicMeter, 1.0);
        const auto speciesKey = static_cast<std::uint8_t>(equation.component);
        const double solidusKelvin = std::max(equation.solidus.referenceTemperatureKelvin, 500.0);
        const double specificHeat = std::max(equation.specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
        const double latentHeat = std::max(equation.latentHeatOfFusionJoulesPerKilogram, 0.0);

        if (density >= 5500.0 && density > highestMetallicDensity) {
            highestMetallicDensity = density;
            catalog.metallicIronSpeciesKey = speciesKey;
            catalog.metallicIronDensityKilogramsPerCubicMeter = density;
            catalog.metallicIronSolidusTemperatureKelvin = solidusKelvin;
            catalog.metallicIronSpecificHeatJoulesPerKilogramKelvin = specificHeat;
            catalog.metallicIronLatentHeatJoulesPerKilogram = latentHeat;
            catalog.metallicSpeciesIronMassFraction = 1.0;
        } else if (equation.partialMeltProductComponent != 0U && equation.metamorphicProductComponent == 0U &&
                   density > bestPrimitiveSilicateDensity) {
            bestPrimitiveSilicateDensity = density;
            catalog.silicateChondriticSpeciesKey = speciesKey;
            catalog.silicateChondriticDensityKilogramsPerCubicMeter = density;
            catalog.silicateChondriticSolidusTemperatureKelvin = solidusKelvin;
            catalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin = specificHeat;
            catalog.silicateChondriticLatentHeatJoulesPerKilogram = latentHeat;
            catalog.silicateSpeciesIronMassFraction = 0.0;
        } else if (bestPrimitiveSilicateDensity == 0.0) {
            const double distanceToChondrite = std::abs(density - 3300.0);
            if (distanceToChondrite < bestFallbackSilicateDistance) {
                bestFallbackSilicateDistance = distanceToChondrite;
                catalog.silicateChondriticSpeciesKey = speciesKey;
                catalog.silicateChondriticDensityKilogramsPerCubicMeter = density;
                catalog.silicateChondriticSolidusTemperatureKelvin = solidusKelvin;
                catalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin = specificHeat;
                catalog.silicateChondriticLatentHeatJoulesPerKilogram = latentHeat;
                catalog.silicateSpeciesIronMassFraction = 0.0;
            }
        }
    }

    if (catalog.silicateChondriticSpeciesKey == 0U && catalog.metallicIronSpeciesKey != 0U) {
        catalog.silicateChondriticSpeciesKey = catalog.metallicIronSpeciesKey;
        catalog.silicateChondriticDensityKilogramsPerCubicMeter = catalog.metallicIronDensityKilogramsPerCubicMeter;
        catalog.silicateChondriticSolidusTemperatureKelvin = catalog.metallicIronSolidusTemperatureKelvin;
        catalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin =
            catalog.metallicIronSpecificHeatJoulesPerKilogramKelvin;
        catalog.silicateChondriticLatentHeatJoulesPerKilogram = catalog.metallicIronLatentHeatJoulesPerKilogram;
        catalog.silicateSpeciesIronMassFraction = catalog.metallicSpeciesIronMassFraction;
    }
    if (catalog.metallicIronSpeciesKey == 0U && catalog.silicateChondriticSpeciesKey != 0U) {
        catalog.metallicIronSpeciesKey = catalog.silicateChondriticSpeciesKey;
        catalog.metallicIronDensityKilogramsPerCubicMeter = catalog.silicateChondriticDensityKilogramsPerCubicMeter;
        catalog.metallicIronSolidusTemperatureKelvin = catalog.silicateChondriticSolidusTemperatureKelvin;
        catalog.metallicIronSpecificHeatJoulesPerKilogramKelvin =
            catalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin;
        catalog.metallicIronLatentHeatJoulesPerKilogram = catalog.silicateChondriticLatentHeatJoulesPerKilogram;
        catalog.metallicSpeciesIronMassFraction = catalog.silicateSpeciesIronMassFraction;
    }
    return catalog;
}

std::vector<PhysicalBolideImpactEvent> generateBolideImpactStreamInExactWindow(
    std::uint64_t bombardmentSeed, std::int64_t beginWholeSeconds, double beginFractionalSeconds,
    std::int64_t endWholeSeconds, double endFractionalSeconds, double planetRadiusMeters,
    double escapeVelocityMetersPerSecond, const BolideSpeciesCatalog& speciesCatalog) {
    std::vector<PhysicalBolideImpactEvent> events;
    if (!(planetRadiusMeters > 0.0) || !std::isfinite(beginFractionalSeconds) || !std::isfinite(endFractionalSeconds)) {
        return events;
    }

    const double maximumFractionalSecond = std::nextafter(1.0, 0.0);
    std::int64_t clampedBeginWhole = beginWholeSeconds < 0 ? 0 : beginWholeSeconds;
    double clampedBeginFractional =
        beginWholeSeconds < 0 ? 0.0 : std::clamp(beginFractionalSeconds, 0.0, maximumFractionalSecond);
    std::int64_t clampedEndWhole = endWholeSeconds < 0 ? 0 : endWholeSeconds;
    double clampedEndFractional =
        endWholeSeconds < 0 ? 0.0 : std::clamp(endFractionalSeconds, 0.0, maximumFractionalSecond);
    if (!isTimestampBefore(clampedBeginWhole, clampedBeginFractional, clampedEndWhole, clampedEndFractional)) {
        return events;
    }

    const std::uint64_t effectiveSeed = canonicalizeBombardmentSeed(bombardmentSeed);
    const double safeEscapeSpeed = std::max(escapeVelocityMetersPerSecond, 0.0);
    const double escapeSpeedSquared = safeEscapeSpeed * safeEscapeSpeed;
    const auto firstBucketIndex = static_cast<std::uint64_t>(clampedBeginWhole / bolideFluxTimeBucketWholeSeconds);

    for (std::uint64_t bucketIndex = firstBucketIndex;; ++bucketIndex) {
        const std::int64_t bucketStartWhole = static_cast<std::int64_t>(bucketIndex) * bolideFluxTimeBucketWholeSeconds;
        if (!isTimestampBefore(bucketStartWhole, 0.0, clampedEndWhole, clampedEndFractional)) {
            break;
        }
        const double bucketStartSeconds = static_cast<double>(bucketStartWhole);
        const double bucketEndSeconds = static_cast<double>(bucketStartWhole + bolideFluxTimeBucketWholeSeconds);
        const double expectedBucketBolides = integrateExpectedMacroImpactCount(bucketStartSeconds, bucketEndSeconds,
                                                                               planetRadiusMeters, safeEscapeSpeed);
        if (!(expectedBucketBolides > 0.0)) {
            continue;
        }

        std::uint64_t bucketStream = advanceDeterministicImpactHash(
            effectiveSeed ^ (bucketIndex * 0x9E3779B97F4A7C15ULL) ^ bucketDomainMixingConstant);
        const std::uint32_t bucketBolideCount = sampleDeterministicPoissonCount(expectedBucketBolides, bucketStream);
        const double upperLocalOffsetSeconds = std::nextafter(bolideFluxTimeBucketSeconds, 0.0);

        for (std::uint32_t localIndex = 0U; localIndex < bucketBolideCount; ++localIndex) {
            bucketStream = advanceDeterministicImpactHash(bucketStream);
            const double uniformTime = hashToUnitOpenClosedDouble(bucketStream);
            bucketStream = advanceDeterministicImpactHash(bucketStream);
            const std::uint64_t hashDirectionFirst = bucketStream;
            bucketStream = advanceDeterministicImpactHash(bucketStream);
            const std::uint64_t hashDirectionSecond = bucketStream;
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

            const double localOffsetSeconds =
                std::clamp(uniformTime * bolideFluxTimeBucketSeconds, 0.0, upperLocalOffsetSeconds);
            const double offsetWholeFloor = std::floor(localOffsetSeconds);
            const std::int64_t impactWholeSeconds = bucketStartWhole + static_cast<std::int64_t>(offsetWholeFloor);
            const double impactFractionalSeconds =
                std::clamp(localOffsetSeconds - offsetWholeFloor, 0.0, maximumFractionalSecond);
            if (!isTimestampAtOrAfter(impactWholeSeconds, impactFractionalSeconds, clampedBeginWhole,
                                      clampedBeginFractional) ||
                !isTimestampBefore(impactWholeSeconds, impactFractionalSeconds, clampedEndWhole,
                                   clampedEndFractional)) {
                continue;
            }
            const double impactTimeSeconds = static_cast<double>(impactWholeSeconds) + impactFractionalSeconds;

            const core::Vector3Double impactDirectionUnit =
                sampleUniformSphereDirection(hashDirectionFirst, hashDirectionSecond);
            const double projectileDiameterMeters = sampleUnifiedProjectileDiameterMeters(
                uniformDiameter, minimumExplicitBolideDiameterMeters, maximumExplicitBolideDiameterMeters);

            // Rayleigh hyperbolic approach speed v_infinity combined with local escape velocity.
            const double approachSpeedMetersPerSecond =
                std::clamp(bolideHyperbolicApproachSpeedScaleMetersPerSecond *
                               std::sqrt(-2.0 * std::log(std::max(1.0 - uniformSpeed, 1.0e-12))),
                           minimumBolideHyperbolicApproachSpeedMetersPerSecond,
                           maximumBolideHyperbolicApproachSpeedMetersPerSecond);
            const double impactSpeedMetersPerSecond =
                std::sqrt(escapeSpeedSquared + approachSpeedMetersPerSecond * approachSpeedMetersPerSecond);

            // Shoemaker (1962) oblique impact angle distribution p(theta) = sin(2*theta) -> theta = asin(sqrt(u)).
            const double impactAngleRadians = std::asin(std::sqrt(std::clamp(uniformAngle, 1.0e-6, 1.0 - 1.0e-6)));
            const double impactAzimuthRadians = 2.0 * std::numbers::pi * uniformAzimuth;

            const bool isMetallicProjectile =
                uniformComposition < metallicBolidePopulationFraction && speciesCatalog.metallicIronSpeciesKey != 0U;
            const std::uint8_t speciesKey = isMetallicProjectile ? speciesCatalog.metallicIronSpeciesKey
                                                                 : speciesCatalog.silicateChondriticSpeciesKey;
            const double projectileDensity = isMetallicProjectile
                                                 ? speciesCatalog.metallicIronDensityKilogramsPerCubicMeter
                                                 : speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;

            const double projectileVolumeCubicMeters = (std::numbers::pi / 6.0) * projectileDiameterMeters *
                                                       projectileDiameterMeters * projectileDiameterMeters;
            const double projectileMassKilograms = projectileDensity * projectileVolumeCubicMeters;
            const double kineticEnergyJoules =
                0.5 * projectileMassKilograms * impactSpeedMetersPerSecond * impactSpeedMetersPerSecond;

            events.push_back(PhysicalBolideImpactEvent{
                .impactTimeSeconds = impactTimeSeconds,
                .impactWholeSeconds = impactWholeSeconds,
                .impactFractionalSeconds = impactFractionalSeconds,
                .impactDirectionUnit = impactDirectionUnit,
                .projectileMassKilograms = projectileMassKilograms,
                .projectileDensityKilogramsPerCubicMeter = projectileDensity,
                .projectileSpeciesKey = speciesKey,
                .impactSpeedMetersPerSecond = impactSpeedMetersPerSecond,
                .impactAngleRadians = impactAngleRadians,
                .impactAzimuthRadians = impactAzimuthRadians,
                .kineticEnergyJoules = kineticEnergyJoules,
            });
        }
    }

    std::ranges::sort(events,
                      [](const PhysicalBolideImpactEvent& left, const PhysicalBolideImpactEvent& right) noexcept {
                          return std::tie(left.impactWholeSeconds, left.impactFractionalSeconds,
                                          left.impactDirectionUnit.coordinateX, left.projectileMassKilograms) <
                                 std::tie(right.impactWholeSeconds, right.impactFractionalSeconds,
                                          right.impactDirectionUnit.coordinateX, right.projectileMassKilograms);
                      });
    return events;
}

std::vector<PhysicalBolideImpactEvent> generateBolideImpactStream(std::uint64_t bombardmentSeed, double beginSeconds,
                                                                  double endSeconds, double planetRadiusMeters,
                                                                  double escapeVelocityMetersPerSecond,
                                                                  const BolideSpeciesCatalog& speciesCatalog) {
    if (!(endSeconds > beginSeconds) || !std::isfinite(beginSeconds) || !std::isfinite(endSeconds)) {
        return {};
    }
    const double safeBegin = std::max(beginSeconds, 0.0);
    const double safeEnd = std::max(endSeconds, safeBegin);
    const double beginFloor = std::floor(safeBegin);
    const double endFloor = std::floor(safeEnd);
    return generateBolideImpactStreamInExactWindow(bombardmentSeed, static_cast<std::int64_t>(beginFloor),
                                                   safeBegin - beginFloor, static_cast<std::int64_t>(endFloor),
                                                   safeEnd - endFloor, planetRadiusMeters,
                                                   escapeVelocityMetersPerSecond, speciesCatalog);
}

} // namespace derivean::simulation::crustalImpacts
