#pragma once

#include "secular-thermal/schema/SecularThermalPlanetState.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::test {

template <typename RecordType, typename... MemberPointers>
[[nodiscard]] inline bool allDoubleFieldsBitIdentical(const RecordType& first, const RecordType& second,
                                                      MemberPointers... members) noexcept {
    return ((std::bit_cast<std::uint64_t>(first.*members) == std::bit_cast<std::uint64_t>(second.*members)) && ...);
}

[[nodiscard]] inline bool areSecularStatesBitIdentical(
    const secularThermal::SecularThermalPlanetState& first,
    const secularThermal::SecularThermalPlanetState& second) noexcept {
    using State = secularThermal::SecularThermalPlanetState;
    using Core = secularThermal::SecularThermalCoreState;
    using Ledger = secularThermal::SecularThermalEnergyLedger;
    using Cell = secularThermal::SecularThermalCellState;
    using Vector3 = math::Vector3Double;
    if (first.completedSubstepCount != second.completedSubstepCount || first.cells.size() != second.cells.size() ||
        first.ledger.allSubstepsWithinEnergyTolerance != second.ledger.allSubstepsWithinEnergyTolerance ||
        first.ledger.energyBalanceWithinTolerance != second.ledger.energyBalanceWithinTolerance ||
        first.activePlumeCount != second.activePlumeCount ||
        first.isMagmaOceanLockedUp != second.isMagmaOceanLockedUp ||
        first.magmaOceanLockupAgeYears != second.magmaOceanLockupAgeYears ||
        first.innerCoreNucleationAgeYears != second.innerCoreNucleationAgeYears) {
        return false;
    }
    if (!allDoubleFieldsBitIdentical(
            first, second, &State::elapsedSeconds, &State::meanMantlePotentialTemperatureKelvin,
            &State::meanLowerMantlePotentialTemperatureKelvin, &State::mantlePotentialTemperatureContrastKelvin,
            &State::meanSurfaceTemperatureKelvin, &State::meanGeothermalHeatFluxWattsPerSquareMeter,
            &State::totalGeothermalPowerWatts, &State::meanMantleMeltFraction, &State::radiogenicPowerWatts,
            &State::solarConstantWattsPerSquareMeter, &State::rootMeanSquareMantleSpeedMetersPerSecond,
            &State::maximumMantleSpeedMetersPerSecond, &State::maximumMantleUpwellingVelocityMetersPerSecond,
            &State::maximumMantleDownwellingVelocityMetersPerSecond, &State::upwellingAreaFraction) ||
        !allDoubleFieldsBitIdentical(first.core, second.core, &Core::coreMantleBoundaryTemperatureKelvin,
                                     &Core::innerCoreRadiusMeters, &Core::innerCoreMassKilograms,
                                     &Core::coreMantleBoundaryTotalPowerWatts, &Core::coreEnthalpyJoules,
                                     &Core::initialCoreEnthalpyJoules) ||
        !allDoubleFieldsBitIdentical(
            first.ledger, second.ledger, &Ledger::initialTotalEnergyJoules, &Ledger::currentTotalEnergyJoules,
            &Ledger::cumulativeRadiogenicEnergyJoules, &Ledger::cumulativeSolarAbsorbedEnergyJoules,
            &Ledger::cumulativeRadiatedEnergyJoules, &Ledger::cumulativeCoreToMantleEnergyJoules,
            &Ledger::energyBalanceResidualJoules, &Ledger::relativeEnergyBalanceResidual,
            &Ledger::lastSubstepEnergyResidualJoules, &Ledger::lastSubstepRelativeEnergyResidual,
            &Ledger::maximumSubstepAbsoluteEnergyResidualJoules, &Ledger::maximumSubstepRelativeEnergyResidual,
            &Ledger::accumulatedAbsoluteSubstepEnergyResidualJoules,
            &Ledger::accumulatedAbsoluteRelativeEnergyResidual)) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < first.cells.size(); ++cellIndex) {
        const auto& firstCell = first.cells[cellIndex];
        const auto& secondCell = second.cells[cellIndex];
        if (!allDoubleFieldsBitIdentical(
                firstCell, secondCell, &Cell::mantlePotentialTemperatureKelvin,
                &Cell::lowerMantlePotentialTemperatureKelvin, &Cell::mantleColumnEnthalpyJoulesPerSquareMeter,
                &Cell::upperMantleColumnEnthalpyJoulesPerSquareMeter,
                &Cell::lowerMantleColumnEnthalpyJoulesPerSquareMeter, &Cell::surfaceTemperatureKelvin,
                &Cell::mantleMeltFraction, &Cell::geothermalHeatFluxWattsPerSquareMeter,
                &Cell::coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter,
                &Cell::absorbedSolarFluxWattsPerSquareMeter, &Cell::outgoingLongwaveFluxWattsPerSquareMeter,
                &Cell::thermalLithosphereThicknessMeters, &Cell::mantleDynamicViscosityPascalSeconds,
                &Cell::mantleConvectionPotentialPascals, &Cell::mantleHorizontalSpeedMetersPerSecond,
                &Cell::mantleUpwellingVelocityMetersPerSecond) ||
            !allDoubleFieldsBitIdentical(firstCell.mantleHorizontalVelocityMetersPerSecond,
                                         secondCell.mantleHorizontalVelocityMetersPerSecond, &Vector3::coordinateX,
                                         &Vector3::coordinateY, &Vector3::coordinateZ)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::test
