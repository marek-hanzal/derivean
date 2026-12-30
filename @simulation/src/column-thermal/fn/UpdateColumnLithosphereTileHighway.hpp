#pragma once

#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnThermal::detail {

inline constexpr std::size_t thermalLithosphereTileSize = 64U;

// Highway SIMD-batched lithosphere + cratonic keel update across a contiguous 64-column stack tile.
// Replaces 2 scalar std::exp calls per solid column with two batched evaluateExponentialBatchHighway calls while
// delegating transient columns crossing the Moho shield or eroding cratonic keels to the exact scalar integrator.
inline void advanceColumnLithosphereAndKeelTileHighway(
    planetColumns::PlanetColumns& columns, std::size_t tileBeginColumnIndex, std::size_t tileCount,
    const std::array<double, thermalLithosphereTileSize>& stratifiedCrustThicknessMeters,
    const std::array<double, thermalLithosphereTileSize>& endMantleLiquidFractions, double durationSeconds) noexcept {
    constexpr double minimumLithosphereMeters = planetColumns::minimumLithosphereThicknessMeters;
    constexpr double maximumLithosphereMeters = planetColumns::maximumLithosphereThicknessMeters;
    constexpr double minimumSquared = minimumLithosphereMeters * minimumLithosphereMeters;
    constexpr double moltenRatePerSecond = 1.0 / moltenLithosphereErosionTimescaleSeconds;
    constexpr double mohoShieldTransitionWidthMeters = 5'000.0;
    constexpr double crustLockupRampLowerFraction = 0.32;
    constexpr double crustLockupRampUpperFraction = 0.48;
    constexpr double mantleLockupRampLowerFraction = 0.60;
    constexpr double mantleLockupRampUpperFraction = 0.80;
    constexpr double activationOverThreeGasConstant =
        thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole /
        (3.0 * material::universalGasConstantJoulesPerMoleKelvin);
    constexpr double inverseReferenceMantleTemperature = 1.0 / referenceConvectingMantleTemperatureKelvin;
    constexpr double piTimesDiffusivity = std::numbers::pi * lithosphereThermalDiffusivitySquareMetersPerSecond;

    const double clampedDurationSeconds = std::max(durationSeconds, 0.0);
    if (!(clampedDurationSeconds > 0.0) || tileCount == 0U) {
        for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
            const std::size_t columnIndex = tileBeginColumnIndex + localIndex;
            columns.lithosphereThicknessMeters[columnIndex] = std::clamp(
                columns.lithosphereThicknessMeters[columnIndex], minimumLithosphereMeters, maximumLithosphereMeters);
            columns.cratonicKeelThicknessMeters[columnIndex] =
                std::max(0.0, columns.cratonicKeelThicknessMeters[columnIndex]);
        }
        return;
    }

    std::array<double, thermalLithosphereTileSize> equilibriumExponents{};
    std::array<double, thermalLithosphereTileSize> equilibriumExponentialFactors{};
    for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
        const std::size_t columnIndex = tileBeginColumnIndex + localIndex;
        const double clampedTemperature = std::max(columns.mantleTemperatureKelvin[columnIndex], 500.0);
        equilibriumExponents[localIndex] = std::clamp(
            activationOverThreeGasConstant * ((1.0 / clampedTemperature) - inverseReferenceMantleTemperature), -2.5,
            1.5);
    }
    thermodynamics::evaluateExponentialBatchHighway(equilibriumExponents.data(), equilibriumExponentialFactors.data(),
                                                    tileCount);

    std::array<std::size_t, thermalLithosphereTileSize> fastLocalIndices{};
    std::array<double, thermalLithosphereTileSize> fastStartSquared{};
    std::array<double, thermalLithosphereTileSize> fastTargetSquared{};
    std::array<double, thermalLithosphereTileSize> fastDecayExponents{};
    std::array<double, thermalLithosphereTileSize> fastDecayFactors{};
    std::size_t fastCount = 0U;

    for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
        const std::size_t columnIndex = tileBeginColumnIndex + localIndex;
        const double currentLithosphereMeters = std::clamp(columns.lithosphereThicknessMeters[columnIndex],
                                                           minimumLithosphereMeters, maximumLithosphereMeters);
        const double currentKeelMeters = std::max(0.0, columns.cratonicKeelThicknessMeters[columnIndex]);
        const double clampedCrustMeters = std::max(0.0, stratifiedCrustThicknessMeters[localIndex]);
        const double crustLiquidFraction = columns.surfaceLiquidFraction[columnIndex];
        const double mantleLiquidFraction = endMantleLiquidFractions[localIndex];
        const double crustErosionMobility =
            math::evaluateSmoothStep(crustLockupRampLowerFraction, crustLockupRampUpperFraction, crustLiquidFraction);
        const double mantleErosionMobility = math::evaluateSmoothStep(
            mantleLockupRampLowerFraction, mantleLockupRampUpperFraction, mantleLiquidFraction);
        const double keelErosionRatePerSecond = mantleErosionMobility * moltenRatePerSecond;

        const double oceanicEquilibriumMeters =
            std::clamp(referenceEquilibriumLithosphereThicknessMeters * equilibriumExponentialFactors[localIndex],
                       minimumEquilibriumLithosphereThicknessMeters, maximumLithosphereMeters);
        const double tectosphereTargetMeters = clampedCrustMeters + currentKeelMeters;
        const double equilibriumLithosphereMeters =
            std::clamp(std::max(oceanicEquilibriumMeters, tectosphereTargetMeters),
                       minimumEquilibriumLithosphereThicknessMeters, maximumLithosphereMeters);
        const double crustCapMeters = std::min(clampedCrustMeters, equilibriumLithosphereMeters);
        const double subMohoShieldWeight =
            (1.0 - mantleErosionMobility) * math::evaluateSmoothStep(0.0, mohoShieldTransitionWidthMeters,
                                                                     currentLithosphereMeters - clampedCrustMeters);
        const double unshieldedCrustMeltFraction = crustErosionMobility * (1.0 - subMohoShieldWeight);
        const double surfaceRetentionWeight = 1.0 - unshieldedCrustMeltFraction;
        const double mantleSupportedTargetMeters =
            crustCapMeters +
            (1.0 - mantleErosionMobility) * std::max(0.0, equilibriumLithosphereMeters - crustCapMeters);
        const double targetLithosphereMeters = std::clamp(surfaceRetentionWeight * mantleSupportedTargetMeters,
                                                          minimumLithosphereMeters, maximumLithosphereMeters);

        const double mohoShieldUpperBoundMeters = clampedCrustMeters + mohoShieldTransitionWidthMeters;
        const bool insideMohoShieldBand = crustErosionMobility > 0.0 && mantleErosionMobility < 1.0 &&
                                          currentLithosphereMeters > clampedCrustMeters &&
                                          currentLithosphereMeters < mohoShieldUpperBoundMeters;
        const bool crossesMohoShieldBand =
            crustErosionMobility > 0.0 && mantleErosionMobility < 1.0 &&
            ((currentLithosphereMeters >= mohoShieldUpperBoundMeters &&
              targetLithosphereMeters < mohoShieldUpperBoundMeters) ||
             (currentLithosphereMeters <= clampedCrustMeters && targetLithosphereMeters > clampedCrustMeters));
        const bool coefficientsVaryAcrossStep = (keelErosionRatePerSecond > 0.0 && currentKeelMeters > 0.0) ||
                                                insideMohoShieldBand || crossesMohoShieldBand;
        if (coefficientsVaryAcrossStep) {
            const ColumnLithosphereThermalUpdate update =
                advanceColumnLithosphereAndKeelSmooth(currentLithosphereMeters, currentKeelMeters, clampedCrustMeters,
                                                      columns.mantleTemperatureKelvin[columnIndex], crustLiquidFraction,
                                                      mantleLiquidFraction, clampedDurationSeconds);
            columns.lithosphereThicknessMeters[columnIndex] = update.lithosphereThicknessMeters;
            columns.cratonicKeelThicknessMeters[columnIndex] = update.cratonicKeelThicknessMeters;
            continue;
        }

        const double targetSquared = targetLithosphereMeters * targetLithosphereMeters;
        const double solidRatePerSecond = piTimesDiffusivity / std::max(targetSquared, 1.0);
        double evolutionRatePerSecond = 0.0;
        if (currentLithosphereMeters <= targetLithosphereMeters) {
            evolutionRatePerSecond = (1.0 - crustErosionMobility) * solidRatePerSecond;
        } else {
            const double erosionMobility = std::max(mantleErosionMobility, unshieldedCrustMeltFraction);
            evolutionRatePerSecond =
                (1.0 - erosionMobility) * solidRatePerSecond + erosionMobility * moltenRatePerSecond;
        }
        columns.cratonicKeelThicknessMeters[columnIndex] = currentKeelMeters;
        if (!(evolutionRatePerSecond > 0.0)) {
            columns.lithosphereThicknessMeters[columnIndex] = currentLithosphereMeters;
            continue;
        }
        fastLocalIndices[fastCount] = localIndex;
        fastStartSquared[fastCount] = currentLithosphereMeters * currentLithosphereMeters;
        fastTargetSquared[fastCount] = targetSquared;
        fastDecayExponents[fastCount] = -evolutionRatePerSecond * clampedDurationSeconds;
        ++fastCount;
    }

    if (fastCount > 0U) {
        thermodynamics::evaluateExponentialBatchHighway(fastDecayExponents.data(), fastDecayFactors.data(), fastCount);
        for (std::size_t fastIndex = 0U; fastIndex < fastCount; ++fastIndex) {
            const std::size_t columnIndex = tileBeginColumnIndex + fastLocalIndices[fastIndex];
            const double nextSquared =
                fastTargetSquared[fastIndex] +
                (fastStartSquared[fastIndex] - fastTargetSquared[fastIndex]) * fastDecayFactors[fastIndex];
            columns.lithosphereThicknessMeters[columnIndex] = std::clamp(
                std::sqrt(std::max(nextSquared, minimumSquared)), minimumLithosphereMeters, maximumLithosphereMeters);
        }
    }
}

} // namespace derivean::simulation::columnThermal::detail
