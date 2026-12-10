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

[[nodiscard]] inline bool areTectonicPlateStatesBitIdentical(
    const tectonicPlates::TectonicPlatePlanetState& first,
    const tectonicPlates::TectonicPlatePlanetState& second) noexcept {
    using PlateState = tectonicPlates::TectonicPlatePlanetState;
    using PlateRecord = tectonicPlates::TectonicPlateRecord;
    using PlateCell = tectonicPlates::TectonicPlateCellState;
    using PlateEdge = tectonicPlates::TectonicPlateEdgeState;
    using Vector3 = math::Vector3Double;
    if (first.nextPlateIdentifier != second.nextPlateIdentifier || first.activePlateCount != second.activePlateCount ||
        first.plateTectonicsOnsetAgeYears != second.plateTectonicsOnsetAgeYears ||
        first.plates.size() != second.plates.size() || first.cells.size() != second.cells.size() ||
        first.edges.size() != second.edges.size()) {
        return false;
    }
    if (!allDoubleFieldsBitIdentical(
            first, second, &PlateState::rootMeanSquarePlateSpeedMetersPerSecond,
            &PlateState::maximumPlateSpeedMetersPerSecond, &PlateState::netLithosphereRotationRadiansPerSecond,
            &PlateState::divergentBoundaryLengthMeters, &PlateState::convergentBoundaryLengthMeters,
            &PlateState::transformBoundaryLengthMeters, &PlateState::meanLithosphereStressPascals,
            &PlateState::maximumLithosphereStressPascals, &PlateState::meanLithosphereDamage,
            &PlateState::rupturedEdgeFraction)) {
        return false;
    }
    for (std::size_t slot = 0U; slot < first.plates.size(); ++slot) {
        const auto& firstRecord = first.plates[slot];
        const auto& secondRecord = second.plates[slot];
        if (firstRecord.plateIdentifier != secondRecord.plateIdentifier ||
            firstRecord.cellCount != secondRecord.cellCount ||
            !allDoubleFieldsBitIdentical(firstRecord, secondRecord, &PlateRecord::areaSquareMeters,
                                         &PlateRecord::areaFraction, &PlateRecord::rootMeanSquareSpeedMetersPerSecond,
                                         &PlateRecord::maximumSpeedMetersPerSecond) ||
            !allDoubleFieldsBitIdentical(firstRecord.centroidDirection, secondRecord.centroidDirection,
                                         &Vector3::coordinateX, &Vector3::coordinateY, &Vector3::coordinateZ) ||
            !allDoubleFieldsBitIdentical(firstRecord.eulerPoleAngularVelocityRadiansPerSecond,
                                         secondRecord.eulerPoleAngularVelocityRadiansPerSecond, &Vector3::coordinateX,
                                         &Vector3::coordinateY, &Vector3::coordinateZ)) {
            return false;
        }
    }
    for (std::size_t cellIndex = 0U; cellIndex < first.cells.size(); ++cellIndex) {
        const auto& firstCell = first.cells[cellIndex];
        const auto& secondCell = second.cells[cellIndex];
        if (firstCell.plateIdentifier != secondCell.plateIdentifier ||
            !allDoubleFieldsBitIdentical(firstCell, secondCell, &PlateCell::lithosphereStressPascals,
                                         &PlateCell::lithosphereYieldStrengthPascals, &PlateCell::lithosphereDamage,
                                         &PlateCell::plateSpeedMetersPerSecond) ||
            !allDoubleFieldsBitIdentical(firstCell.plateVelocityMetersPerSecond,
                                         secondCell.plateVelocityMetersPerSecond, &Vector3::coordinateX,
                                         &Vector3::coordinateY, &Vector3::coordinateZ)) {
            return false;
        }
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < first.edges.size(); ++edgeIndex) {
        const auto& firstEdge = first.edges[edgeIndex];
        const auto& secondEdge = second.edges[edgeIndex];
        if (firstEdge.boundaryKind != secondEdge.boundaryKind ||
            !allDoubleFieldsBitIdentical(firstEdge, secondEdge, &PlateEdge::damage, &PlateEdge::stressPascals,
                                         &PlateEdge::yieldStrengthPascals, &PlateEdge::normalConvergenceMetersPerSecond,
                                         &PlateEdge::tangentialSlipMetersPerSecond)) {
            return false;
        }
    }
    return true;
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
        first.innerCoreNucleationAgeYears != second.innerCoreNucleationAgeYears ||
        !areTectonicPlateStatesBitIdentical(first.tectonicPlates, second.tectonicPlates)) {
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
