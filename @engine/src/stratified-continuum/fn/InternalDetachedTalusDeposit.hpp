#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::stratifiedContinuum::detail {

struct DetachedTalusDeposit {
    double solidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double solidVolumeDepthMeters = 0.0;
    std::array<double, solidConstituentEndMemberCount> constituentSolidMassPerAreaKilogramsPerSquareMeter{};
    double carrierFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> soluteMassPerAreaKilogramsPerSquareMeter{};
    std::uint32_t materialPropertyRowIndex = 0U;
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    double weightedTemperatureSum = 0.0;

    [[nodiscard]] bool hasAnyMass() const noexcept {
        if (solidMassPerAreaKilogramsPerSquareMeter > 0.0 || carrierFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
            return true;
        }
        for (const double soluteMass : soluteMassPerAreaKilogramsPerSquareMeter) {
            if (soluteMass > 0.0) {
                return true;
            }
        }
        return false;
    }
};

struct DirectionalLateralTalusDrop {
    DetachedTalusDeposit deposit{};
    double dropElevationMeters = std::numeric_limits<double>::infinity();
};

inline void accumulateDetachedMatter(
    DetachedTalusDeposit& deposit, const StratifiedColumnSpan& sourceSpan, double solidMassRemoved,
    double fluidMassRemoved, const std::array<double, maximumReactiveSoluteSpeciesCount>& soluteMassRemoved) noexcept {
    if (solidMassRemoved <= 0.0 && fluidMassRemoved <= 0.0) {
        return;
    }
    const double sourceDensity =
        std::max(static_cast<double>(sourceSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
    if (solidMassRemoved > deposit.solidMassPerAreaKilogramsPerSquareMeter) {
        deposit.materialPropertyRowIndex = sourceSpan.materialPropertyRowIndex;
    }
    if (fluidMassRemoved > deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter) {
        deposit.carrierFluidPropertyRowIndex = sourceSpan.carrierFluidPropertyRowIndex;
    }
    deposit.solidMassPerAreaKilogramsPerSquareMeter += solidMassRemoved;
    deposit.solidVolumeDepthMeters += solidMassRemoved / sourceDensity;
    for (std::size_t constituentIndex = 0U; constituentIndex < solidConstituentEndMemberCount; ++constituentIndex) {
        deposit.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex] +=
            solidMassRemoved * sourceSpan.constituentSolidMassFractions[constituentIndex];
    }
    deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter += fluidMassRemoved;
    deposit.weightedTemperatureSum += solidMassRemoved * static_cast<double>(sourceSpan.temperatureKelvin);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex] += soluteMassRemoved[speciesIndex];
    }
}

inline void drainDepositFraction(
    const DetachedTalusDeposit& deposit, double fraction, double& drainedSolidPerAreaInOut,
    double& drainedFluidPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) noexcept {
    if (fraction <= 0.0) {
        return;
    }
    drainedSolidPerAreaInOut += deposit.solidMassPerAreaKilogramsPerSquareMeter * fraction;
    drainedFluidPerAreaInOut += deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter * fraction;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        drainedSolutePerAreaInOut[speciesIndex] +=
            deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex] * fraction;
    }
}

} // namespace derivean::engine::stratifiedContinuum::detail
