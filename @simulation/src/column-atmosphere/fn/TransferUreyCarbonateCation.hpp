#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-columns/schema/SurfaceFluidAndSoluteExchange.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAtmosphere::detail {

// Result of debiting or crediting stoichiometric CaO cation mass [kg] during Urey silicate carbonation / metamorphic
// decarbonation on one column (CaSiO3 + CO2 <-> CaCO3 + SiO2; r_CaO = 56.0774 / 44.0095).
struct UreyCationTransferOutput {
    double deltaVolatileInternalEnergyJoules = 0.0;
    planetColumns::SurfaceFluidAndSoluteExchange surfaceExchange{};
};

inline void refreshColumnCrustThermalStateAfterCationTransfer(planetColumns::PlanetColumns& columns,
                                                              std::size_t columnIndex) noexcept {
    const double crustMass = columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
                             columns.surfaceIronMassKilograms[columnIndex];
    if (crustMass > 0.0) {
        const double felsicFraction = std::clamp(columns.felsicMassKilograms[columnIndex] / crustMass, 0.0, 1.0);
        const double ironFraction = std::clamp(columns.surfaceIronMassKilograms[columnIndex] / crustMass, 0.0, 1.0);
        const auto thermal = planetColumns::invertCrustSpecificEnthalpy(
            std::max(0.0, columns.crustInternalEnergyJoules[columnIndex]) / crustMass, felsicFraction, ironFraction);
        columns.crustTemperatureKelvin[columnIndex] = std::max(thermal.temperatureKelvin, 1.0);
        columns.surfaceLiquidFraction[columnIndex] = thermal.liquidFraction;
    } else {
        columns.crustInternalEnergyJoules[columnIndex] = 0.0;
        columns.surfaceLiquidFraction[columnIndex] = 0.0;
    }
}

// Computes an upper bound [J/kg CaO] on enthalpy that can be drawn safely from volatileAndAtmosphereInternalEnergy
// across a parallel decarbonation or subduction withdrawal pass without ever driving volatile internal energy negative.
[[nodiscard]] inline double computeSafeCationReturnEnthalpyPerKilogram(
    const planetColumns::PlanetColumns& columns, double maximumCarbonDioxideWithdrawnKilograms,
    double referenceSurfaceTemperatureKelvin) noexcept {
    if (!columns.parameters.enableAtmosphere || !(maximumCarbonDioxideWithdrawnKilograms > 0.0) ||
        !(columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules > 0.0)) {
        return 0.0;
    }
    const double maximumCalciumOxideMass =
        maximumCarbonDioxideWithdrawnKilograms * stoichiometricCarbonateCationMassPerCarbonDioxideMass;
    const double carriedSpecificEnthalpy =
        crustalCarbonateSpecificHeatJoulesPerKilogramKelvin * std::max(referenceSurfaceTemperatureKelvin, 1.0);
    const double reservoirCeilingPerKilogram =
        (0.5 * columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules) / std::max(maximumCalciumOxideMass, 1.0);
    return std::min(carriedSpecificEnthalpy, reservoirCeilingPerKilogram);
}

// Debits stoichiometric CaO = r_CaO * addedCarbonDioxideKilograms from columnIndex's host silicate (mafic crust first,
// then felsic crust, then mantle fallback) with exact energy conservation and E <-> T consistency. Must be called
// before refreshing derived column aggregates (or refreshes them internally after silicate removal).
[[nodiscard]] inline UreyCationTransferOutput debitUreyCarbonateCationFromColumnSilicate(
    planetColumns::PlanetColumns& columns, std::size_t columnIndex, double cellAreaSquareMeters,
    double addedCarbonDioxideKilograms) noexcept {
    UreyCationTransferOutput output{};
    const double neededCalciumOxide =
        std::max(0.0, addedCarbonDioxideKilograms) * stoichiometricCarbonateCationMassPerCarbonDioxideMass;
    if (!(neededCalciumOxide > 0.0)) {
        return output;
    }

    const double inverseArea = 1.0 / std::max(cellAreaSquareMeters, 1.0);
    const double preBasalt = columns.basaltMassKilograms[columnIndex];
    const double preFelsic = columns.felsicMassKilograms[columnIndex];
    const double preIron = columns.surfaceIronMassKilograms[columnIndex];
    const double preCrustMass = preBasalt + preFelsic + preIron;
    const double preCrustEnergy = columns.crustInternalEnergyJoules[columnIndex];
    const double preCrustTemperature = std::max(columns.crustTemperatureKelvin[columnIndex], 1.0);

    const double requestedMafic = std::min(preBasalt, neededCalciumOxide);
    const double requestedFelsic = std::min(preFelsic, std::max(0.0, neededCalciumOxide - requestedMafic));
    double takenFromCrust = 0.0;
    if (requestedMafic > 0.0 || requestedFelsic > 0.0) {
        const auto removal = columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
            columns.stratigraphy, columnIndex, requestedMafic * inverseArea, requestedFelsic * inverseArea, 0.0, 0.0,
            0.0, 0.0, 0.0, false);
        const double actualMafic =
            removal.removedMaficSilicateMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
        const double actualFelsic =
            removal.removedFelsicSilicateMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
        takenFromCrust = actualMafic + actualFelsic;
        if (removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
            output.surfaceExchange.surfaceRunoffWaterMassKilograms +=
                planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                    columns, columnIndex,
                    removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
        }
        output.surfaceExchange.dissolvedCarbonateSoluteMassKilograms +=
            removal.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
        output.surfaceExchange.dissolvedSilicaSoluteMassKilograms +=
            removal.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
        output.surfaceExchange.dissolvedHaliteSaltMassKilograms +=
            removal.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;

        const double postBasalt = std::max(0.0, preBasalt - actualMafic);
        const double postFelsic = std::max(0.0, preFelsic - actualFelsic);
        const double postCrustMass = postBasalt + postFelsic + preIron;
        if (postCrustMass > 0.0 && preCrustMass > 0.0) {
            if (columns.parameters.enableAtmosphere) {
                const double postFelsicFraction = std::clamp(postFelsic / postCrustMass, 0.0, 1.0);
                const double postIronFraction = std::clamp(preIron / postCrustMass, 0.0, 1.0);
                const double targetPostEnergy =
                    std::clamp(postCrustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                                   preCrustTemperature, postFelsicFraction, postIronFraction),
                               0.0, preCrustEnergy);
                columns.crustInternalEnergyJoules[columnIndex] = targetPostEnergy;
                output.deltaVolatileInternalEnergyJoules += (preCrustEnergy - targetPostEnergy);
            }
            const double postFelsicFraction = std::clamp(postFelsic / postCrustMass, 0.0, 1.0);
            const double postIronFraction = std::clamp(preIron / postCrustMass, 0.0, 1.0);
            const auto thermal = planetColumns::invertCrustSpecificEnthalpy(
                columns.crustInternalEnergyJoules[columnIndex] / postCrustMass, postFelsicFraction, postIronFraction);
            columns.crustTemperatureKelvin[columnIndex] = std::max(thermal.temperatureKelvin, 1.0);
            columns.surfaceLiquidFraction[columnIndex] = thermal.liquidFraction;
        } else if (preCrustEnergy > 0.0) {
            columns.crustInternalEnergyJoules[columnIndex] = 0.0;
            columns.surfaceLiquidFraction[columnIndex] = 0.0;
            if (columns.parameters.enableAtmosphere) {
                output.deltaVolatileInternalEnergyJoules += preCrustEnergy;
            } else {
                columns.mantleInternalEnergyJoules[columnIndex] += preCrustEnergy;
            }
        }
    }

    const double remainingCalciumOxide = std::max(0.0, neededCalciumOxide - takenFromCrust);
    if (remainingCalciumOxide > 0.0) {
        const double preMantleMass = columns.mantleMassKilograms[columnIndex];
        const double takeMantle = std::min(remainingCalciumOxide, std::max(0.0, preMantleMass - 1.0));
        if (takeMantle > 0.0) {
            const double preMantleEnergy = columns.mantleInternalEnergyJoules[columnIndex];
            const double preMantleTemperature = std::max(columns.mantleTemperatureKelvin[columnIndex], 1.0);
            const double postMantleMass = preMantleMass - takeMantle;
            columns.mantleMassKilograms[columnIndex] = postMantleMass;
            if (columns.parameters.enableAtmosphere) {
                const double targetMantleEnergy = std::clamp(
                    postMantleMass * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(preMantleTemperature), 1.0,
                    preMantleEnergy);
                columns.mantleInternalEnergyJoules[columnIndex] = targetMantleEnergy;
                output.deltaVolatileInternalEnergyJoules += (preMantleEnergy - targetMantleEnergy);
            }
            columns.mantleTemperatureKelvin[columnIndex] =
                std::max(1.0, planetColumns::invertMantleSpecificEnthalpy(
                                  columns.mantleInternalEnergyJoules[columnIndex] / postMantleMass)
                                  .temperatureKelvin);
        }
    }
    return output;
}

// Credits stoichiometric CaO = r_CaO * removedCarbonDioxideKilograms back to columnIndex's mantle (for subduction) or
// crustal mafic silicate (for metamorphic/thermal decarbonation) and returns the signed change to
// atmosphere.volatileAndAtmosphereInternalEnergyJoules (<= 0). Caller refreshes derived aggregates when !routeToMantle.
[[nodiscard]] inline double creditUreyCarbonateCationToColumnSilicate(
    planetColumns::PlanetColumns& columns, std::size_t columnIndex, double cellAreaSquareMeters,
    double removedCarbonDioxideKilograms, bool routeToMantle, double safeEnthalpyPerKilogramCaO,
    bool alreadyAddedToStratigraphy = false) noexcept {
    const double freedCalciumOxide =
        std::max(0.0, removedCarbonDioxideKilograms) * stoichiometricCarbonateCationMassPerCarbonDioxideMass;
    if (!(freedCalciumOxide > 0.0)) {
        return 0.0;
    }
    const double transferredEnergy = std::max(0.0, freedCalciumOxide * safeEnthalpyPerKilogramCaO);
    if (routeToMantle) {
        const double updatedMantleMass = columns.mantleMassKilograms[columnIndex] + freedCalciumOxide;
        columns.mantleMassKilograms[columnIndex] = updatedMantleMass;
        columns.mantleInternalEnergyJoules[columnIndex] += transferredEnergy;
        columns.mantleTemperatureKelvin[columnIndex] =
            std::max(1.0, planetColumns::invertMantleSpecificEnthalpy(columns.mantleInternalEnergyJoules[columnIndex] /
                                                                      updatedMantleMass)
                              .temperatureKelvin);
        return -transferredEnergy;
    }

    if (!alreadyAddedToStratigraphy) {
        const double freedPerArea = freedCalciumOxide / std::max(cellAreaSquareMeters, 1.0);
        const std::uint8_t activeCount = columns.stratigraphy.activeUnitCount[columnIndex];
        if (activeCount > 0U && activeCount <= columns.stratigraphy.layers.size()) {
            const std::uint32_t topIndex = static_cast<std::uint32_t>(activeCount - 1U);
            auto unit = columnStratigraphy::readStratigraphicHorizonUnit(columns.stratigraphy, columnIndex, topIndex);
            unit.maficSilicateMassPerAreaKilogramsPerSquareMeter += freedPerArea;
            columnStratigraphy::clampStratigraphicHorizonUnitInPlace(unit);
            columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, columnIndex, topIndex, unit);
        } else {
            columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(columns.stratigraphy, columnIndex, freedPerArea,
                                                                        0.0, 0.0F, 0U);
        }
    }
    columns.crustInternalEnergyJoules[columnIndex] += transferredEnergy;
    return -transferredEnergy;
}

} // namespace derivean::simulation::columnAtmosphere::detail
