#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::test {

// Compares every conserved and derived scalar field of two StratifiedMatterVolume RLE buffers bitwise.
[[nodiscard]] inline bool areStratifiedVolumeSpansBitwiseIdentical(
    const stratifiedContinuum::StratifiedMatterVolume& left,
    const stratifiedContinuum::StratifiedMatterVolume& right) noexcept {
    if (left.columnSpanOffsets != right.columnSpanOffsets || left.spans.size() != right.spans.size()) {
        return false;
    }
    const auto equalDouble = [](double first, double second) noexcept {
        return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
    };
    const auto equalFloat = [](float first, float second) noexcept {
        return std::bit_cast<std::uint32_t>(first) == std::bit_cast<std::uint32_t>(second);
    };
    for (std::size_t index = 0U; index < left.spans.size(); ++index) {
        const auto& firstSpan = left.spans[index];
        const auto& secondSpan = right.spans[index];
        if (firstSpan.materialPropertyRowIndex != secondSpan.materialPropertyRowIndex ||
            firstSpan.carrierFluidPropertyRowIndex != secondSpan.carrierFluidPropertyRowIndex ||
            !equalDouble(firstSpan.bottomElevationMeters, secondSpan.bottomElevationMeters) ||
            !equalDouble(firstSpan.topElevationMeters, secondSpan.topElevationMeters) ||
            !equalDouble(firstSpan.solidMassKilogramsPerSquareMeter, secondSpan.solidMassKilogramsPerSquareMeter) ||
            !equalDouble(firstSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                         secondSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter) ||
            !equalFloat(firstSpan.porosityFraction, secondSpan.porosityFraction) ||
            !equalFloat(firstSpan.cementationFraction, secondSpan.cementationFraction) ||
            !equalFloat(firstSpan.brittleDamageFraction, secondSpan.brittleDamageFraction) ||
            !equalFloat(firstSpan.temperatureKelvin, secondSpan.temperatureKelvin) ||
            !equalFloat(firstSpan.fracturePermeabilityScale, secondSpan.fracturePermeabilityScale) ||
            !equalFloat(firstSpan.reactiveSurfaceAreaScale, secondSpan.reactiveSurfaceAreaScale) ||
            !equalFloat(firstSpan.poreFluid.saturationFraction, secondSpan.poreFluid.saturationFraction)) {
            return false;
        }
        for (std::size_t constituent = 0U; constituent < stratifiedContinuum::solidConstituentEndMemberCount;
             ++constituent) {
            if (!equalDouble(firstSpan.constituentSolidMassFractions[constituent],
                             secondSpan.constituentSolidMassFractions[constituent])) {
                return false;
            }
        }
        for (std::size_t species = 0U; species < stratifiedContinuum::maximumReactiveSoluteSpeciesCount; ++species) {
            if (!equalDouble(firstSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[species],
                             secondSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[species])) {
                return false;
            }
        }
    }
    return true;
}

} // namespace derivean::engine::test
