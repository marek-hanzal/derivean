#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere::detail {

void exchangeMantleVolatileEnthalpy(planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
                                    const ColumnAtmosphereStepSummary& summary,
                                    const AtmosphereOutgassingStepResult& outgassingResult,
                                    double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin,
                                    core::WorkQueue* workQueue) {
    // 3c. Conservative mantle-volatile enthalpy exchange: route isothermal-at-T_m magma-ocean exsolution, volcanic
    //     degassing, subduction-return heating (CO2, H2O, N2), and exact mantle-dissolved volatile sensible enthalpy
    //     changes directly to mantle columns regardless of surface melt fraction so neither mantle cooling leaks into
    //     thin crust nor surface/bolide heating leaks into the deep mantle.
    auto& atmosphere = columns.atmosphere;
    const double totalMantleOutgassedWater =
        summary.magmaOceanDegassedWaterMassKilograms + summary.volcanicOutgassedWaterMassKilograms;
    const double totalMantleOutgassedCarbonDioxide =
        summary.magmaOceanDegassedCarbonDioxideMassKilograms + summary.volcanicOutgassedCarbonDioxideMassKilograms;
    const double totalMantleOutgassedNitrogen =
        summary.magmaOceanDegassedNitrogenMassKilograms + summary.volcanicOutgassedNitrogenMassKilograms;
    const double mantleReactionEnthalpyChangeJoules =
        totalMantleOutgassedWater *
            (computeWaterVaporSpecificEnthalpyJoulesPerKilogram(meanMantleTemperatureKelvin) -
             computeMantleDissolvedWaterSpecificEnthalpyJoulesPerKilogram(meanMantleTemperatureKelvin)) +
        totalMantleOutgassedCarbonDioxide *
            (carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin -
             mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin) *
            meanMantleTemperatureKelvin +
        totalMantleOutgassedNitrogen *
            (nitrogenGasSpecificHeatJoulesPerKilogramKelvin -
             mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin) *
            meanMantleTemperatureKelvin +
        outgassingResult.subductedMantleReturnCarbonDioxideKilograms *
            (mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin * meanMantleTemperatureKelvin -
             crustalCarbonateSpecificHeatJoulesPerKilogramKelvin * meanSurfaceTemperatureKelvin) +
        outgassingResult.subductedMantleReturnWaterKilograms *
            (computeMantleDissolvedWaterSpecificEnthalpyJoulesPerKilogram(meanMantleTemperatureKelvin) -
             computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(meanSurfaceTemperatureKelvin)) +
        outgassingResult.subductedMantleReturnNitrogenKilograms *
            (mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin * meanMantleTemperatureKelvin -
             nitrogenGasSpecificHeatJoulesPerKilogramKelvin * meanSurfaceTemperatureKelvin) +
        outgassingResult.volcanicOutgassedSaltKilograms * evaporiteSaltSpecificHeatJoulesPerKilogramKelvin *
            (meanSurfaceTemperatureKelvin - meanMantleTemperatureKelvin);

    double mantleVolatileSensibleIntoMantleJoules = 0.0;
    if (atmosphere.lastEquilibratedMantleTemperatureKelvin > 0.0) {
        const double preReactionMantleWaterMass =
            std::max(0.0, atmosphere.mantleWaterMassKilograms + totalMantleOutgassedWater -
                              outgassingResult.subductedMantleReturnWaterKilograms);
        const double preReactionMantleCarbonDioxideMass =
            std::max(0.0, atmosphere.mantleCarbonDioxideMassKilograms + totalMantleOutgassedCarbonDioxide -
                              outgassingResult.subductedMantleReturnCarbonDioxideKilograms);
        const double preReactionMantleNitrogenMass =
            std::max(0.0, atmosphere.mantleNitrogenMassKilograms + totalMantleOutgassedNitrogen -
                              outgassingResult.subductedMantleReturnNitrogenKilograms);
        const double preReactionMantleSaltMass =
            std::max(0.0, atmosphere.mantleSaltMassKilograms + outgassingResult.volcanicOutgassedSaltKilograms);
        const double preReactionMantleVolatileHeatCapacity =
            preReactionMantleWaterMass * waterVaporSpecificHeatJoulesPerKilogramKelvin +
            (preReactionMantleCarbonDioxideMass + preReactionMantleNitrogenMass) *
                mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin +
            preReactionMantleSaltMass * evaporiteSaltSpecificHeatJoulesPerKilogramKelvin;
        mantleVolatileSensibleIntoMantleJoules =
            preReactionMantleVolatileHeatCapacity *
            (atmosphere.lastEquilibratedMantleTemperatureKelvin - meanMantleTemperatureKelvin);
    }

    const double postReactionMantleVolatileHeatCapacity =
        atmosphere.mantleWaterMassKilograms * waterVaporSpecificHeatJoulesPerKilogramKelvin +
        (atmosphere.mantleCarbonDioxideMassKilograms + atmosphere.mantleNitrogenMassKilograms) *
            mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin +
        atmosphere.mantleSaltMassKilograms * evaporiteSaltSpecificHeatJoulesPerKilogramKelvin;
    const double effectiveMantleRockHeatCapacity =
        std::max(workingSurface.totalMantleMassKilograms, 0.0) *
        planetColumns::mantleSpecificHeatCapacityAtTemperatureJoulesPerKilogramKelvin(meanMantleTemperatureKelvin);
    const double coupledMantleRockShare =
        effectiveMantleRockHeatCapacity > 0.0
            ? (effectiveMantleRockHeatCapacity /
               (effectiveMantleRockHeatCapacity + postReactionMantleVolatileHeatCapacity))
            : 0.0;
    const double rawEnergyIntoMantleJoules =
        (mantleVolatileSensibleIntoMantleJoules - mantleReactionEnthalpyChangeJoules) * coupledMantleRockShare;
    const double desiredEnergyIntoMantleJoules =
        rawEnergyIntoMantleJoules > 0.0
            ? std::min(rawEnergyIntoMantleJoules,
                       atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12))
            : rawEnergyIntoMantleJoules;
    if (std::abs(desiredEnergyIntoMantleJoules) > 1.0) {
        const double appliedEnergyIntoMantle =
            transferGlobalMantleThermalEnergy(columns, desiredEnergyIntoMantleJoules, workingSurface.totalSolidAngle,
                                              workingSurface.totalMantleEnergyJoules, workQueue);
        atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergyIntoMantle;
        if (std::abs(appliedEnergyIntoMantle) > 0.0) {
            workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
        }
    }
}

} // namespace derivean::simulation::columnAtmosphere::detail
