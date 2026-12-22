#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

struct BolideBucketEventRandomDraws {
    double uniformTimeFraction = 0.0;
    std::uint64_t directionFirstHash = 0U;
    std::uint64_t directionSecondHash = 0U;
    double uniformDiameterSample = 0.0;
    double uniformSpeedSample = 0.0;
    double uniformAngleSample = 0.0;
    double uniformAzimuthSample = 0.0;
    double uniformCompositionSample = 0.0;
};

struct SampledBolideProjectileProperties {
    std::uint8_t projectileSpeciesKey = 0U;
    double projectileDensityKilogramsPerCubicMeter = 3300.0;
    double projectileVolumeCubicMeters = 0.0;
    double projectileMassKilograms = 0.0;
    double kineticEnergyJoules = 0.0;
};

[[nodiscard]] inline core::Vector3Double sampleUniformSphereDirection(std::uint64_t firstHash,
                                                                      std::uint64_t secondHash) noexcept {
    const double cosinePolar = 1.0 - 2.0 * hashToUnitOpenClosedDouble(firstHash);
    const double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
    const double azimuthRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(secondHash);
    return {sinePolar * std::cos(azimuthRadians), cosinePolar, sinePolar * std::sin(azimuthRadians)};
}

// Seeded stochastic Poisson count draw (Knuth exact for mean < 32, Box-Muller normal for larger means).
[[nodiscard]] inline std::uint32_t sampleDeterministicPoissonCount(double expectedMean,
                                                                   std::uint64_t& streamState) noexcept {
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
    const double sampled = std::round(expectedMean + std::sqrt(expectedMean) * standardNormal);
    return static_cast<std::uint32_t>(std::clamp(sampled, 0.0, 4096.0));
}

// Advances one bolide slot's 8 deterministic hashes in canonical order so stream progression stays window-independent.
[[nodiscard]] inline BolideBucketEventRandomDraws drawBolideBucketEventRandomDraws(
    std::uint64_t& bucketStreamState) noexcept {
    BolideBucketEventRandomDraws draws{};
    bucketStreamState = advanceDeterministicImpactHash(bucketStreamState);
    draws.uniformTimeFraction = hashToUnitOpenClosedDouble(bucketStreamState);
    bucketStreamState = advanceDeterministicImpactHash(bucketStreamState);
    draws.directionFirstHash = bucketStreamState;
    bucketStreamState = advanceDeterministicImpactHash(bucketStreamState);
    draws.directionSecondHash = bucketStreamState;
    bucketStreamState = advanceDeterministicImpactHash(bucketStreamState);
    draws.uniformDiameterSample = hashToUnitOpenClosedDouble(bucketStreamState);
    bucketStreamState = advanceDeterministicImpactHash(bucketStreamState);
    draws.uniformSpeedSample = hashToUnitOpenClosedDouble(bucketStreamState);
    bucketStreamState = advanceDeterministicImpactHash(bucketStreamState);
    draws.uniformAngleSample = hashToUnitOpenClosedDouble(bucketStreamState);
    bucketStreamState = advanceDeterministicImpactHash(bucketStreamState);
    draws.uniformAzimuthSample = hashToUnitOpenClosedDouble(bucketStreamState);
    bucketStreamState = advanceDeterministicImpactHash(bucketStreamState);
    draws.uniformCompositionSample = hashToUnitOpenClosedDouble(bucketStreamState);
    return draws;
}

// Rayleigh hyperbolic approach speed combined with local planetary escape velocity squared.
[[nodiscard]] inline double sampleBolideImpactSpeedMetersPerSecond(double uniformSpeedSample,
                                                                   double escapeSpeedSquared) noexcept {
    const double approachSpeedMetersPerSecond = std::clamp(
        bolideHyperbolicApproachSpeedScaleMetersPerSecond *
            std::sqrt(-2.0 * std::log(std::max(1.0 - uniformSpeedSample, 1.0e-12))),
        minimumBolideHyperbolicApproachSpeedMetersPerSecond, maximumBolideHyperbolicApproachSpeedMetersPerSecond);
    return std::sqrt(escapeSpeedSquared + approachSpeedMetersPerSecond * approachSpeedMetersPerSecond);
}

// Samples projectile composition (chondritic silicate vs. metallic iron), density, volume, mass, and kinetic energy.
[[nodiscard]] inline SampledBolideProjectileProperties sampleBolideProjectileProperties(
    double uniformCompositionSample, double projectileDiameterMeters, double impactSpeedMetersPerSecond,
    const BolideSpeciesCatalog& speciesCatalog) noexcept {
    const bool isMetallicProjectile =
        uniformCompositionSample < metallicBolidePopulationFraction && speciesCatalog.metallicIronSpeciesKey != 0U;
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
    return SampledBolideProjectileProperties{
        .projectileSpeciesKey = speciesKey,
        .projectileDensityKilogramsPerCubicMeter = projectileDensity,
        .projectileVolumeCubicMeters = projectileVolumeCubicMeters,
        .projectileMassKilograms = projectileMassKilograms,
        .kineticEnergyJoules = kineticEnergyJoules,
    };
}

[[nodiscard]] inline PhysicalBolideImpactEvent sampleBolideImpactEventFromDraws(
    const BolideBucketEventRandomDraws& draws, double impactTimeSeconds, std::int64_t impactWholeSeconds,
    double impactFractionalSeconds, double minimumProjectileDiameterMeters, double maximumProjectileDiameterMeters,
    double escapeSpeedSquared, double impactAngleRadians, const BolideSpeciesCatalog& speciesCatalog) noexcept {
    const core::Vector3Double impactDirectionUnit =
        sampleUniformSphereDirection(draws.directionFirstHash, draws.directionSecondHash);
    const double projectileDiameterMeters = sampleUnifiedProjectileDiameterMeters(
        draws.uniformDiameterSample, minimumProjectileDiameterMeters, maximumProjectileDiameterMeters);
    const double impactSpeedMetersPerSecond =
        sampleBolideImpactSpeedMetersPerSecond(draws.uniformSpeedSample, escapeSpeedSquared);
    const double impactAzimuthRadians = 2.0 * std::numbers::pi * draws.uniformAzimuthSample;
    const SampledBolideProjectileProperties projectile = sampleBolideProjectileProperties(
        draws.uniformCompositionSample, projectileDiameterMeters, impactSpeedMetersPerSecond, speciesCatalog);
    return PhysicalBolideImpactEvent{
        .impactTimeSeconds = impactTimeSeconds,
        .impactWholeSeconds = impactWholeSeconds,
        .impactFractionalSeconds = impactFractionalSeconds,
        .impactDirectionUnit = impactDirectionUnit,
        .projectileMassKilograms = projectile.projectileMassKilograms,
        .projectileDensityKilogramsPerCubicMeter = projectile.projectileDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = projectile.projectileSpeciesKey,
        .impactSpeedMetersPerSecond = impactSpeedMetersPerSecond,
        .impactAngleRadians = impactAngleRadians,
        .impactAzimuthRadians = impactAzimuthRadians,
        .kineticEnergyJoules = projectile.kineticEnergyJoules,
    };
}

} // namespace derivean::simulation::crustalImpacts
