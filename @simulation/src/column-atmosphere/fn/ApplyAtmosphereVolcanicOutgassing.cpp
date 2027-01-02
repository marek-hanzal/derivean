#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/DeepMantleWaterStorageCapacity.hpp"
#include "column-atmosphere/fn/MagmaOceanVolatileEquilibrium.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere::detail {

void applySubductionAndMetamorphicVolatileRecycling(
    planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
    const VolcanicAtmosphereForcing& volcanicForcing, double volcanicMagmaMassKilograms, double durationSeconds,
    double gravityMetersPerSecondSquared, double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin,
    bool applySecularWeatheringAndEscape, AtmosphereOutgassingStepResult& outgassingResult,
    ColumnAtmosphereStepSummary& summary, core::WorkQueue* workQueue);

AtmosphereOutgassingStepResult applyAtmosphereMagmaOceanAndVolcanicOutgassing(
    planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
    const VolcanicAtmosphereForcing& volcanicForcing, double durationSeconds, double gravityMetersPerSecondSquared,
    double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin, bool applySecularWeatheringAndEscape,
    ColumnAtmosphereStepSummary& summary, core::WorkQueue* workQueue) {
    AtmosphereOutgassingStepResult outgassingResult{};
    auto& atmosphere = columns.atmosphere;
    const double surfaceArea = workingSurface.totalSurfaceAreaSquareMeters;

    // 1. Coupled Dalton magma-ocean crystallization exsolution (Elkins-Tanton 2008; Bower et al. 2019 Eq. 2).
    const double currentMagmaOceanFraction =
        computeEquilibratingMagmaOceanFraction(workingSurface.meanSurfaceLiquidFraction, meanMantleTemperatureKelvin);
    if (currentMagmaOceanFraction < atmosphere.minimumObservedMagmaOceanFraction) {
        atmosphere.minimumObservedMagmaOceanFraction = currentMagmaOceanFraction;
        const double equilibratingMeltMass =
            currentMagmaOceanFraction * std::max(workingSurface.totalMantleMassKilograms, 0.0);

        const double totalCondensedSurfaceWater =
            atmosphere.condensedSurfaceWaterMassKilograms + workingSurface.totalSpatialSurfaceWaterMassKilograms;
        const double totalWater = atmosphere.mantleWaterMassKilograms + atmosphere.atmosphericWaterVaporMassKilograms +
                                  totalCondensedSurfaceWater + workingSurface.totalCrustalPoreFluidMassKilograms;
        const double releasableMantleWater =
            std::max(0.0, atmosphere.mantleWaterMassKilograms - totalWater * deepMantleWaterRetentionFraction);
        const double currentSurfaceWater = atmosphere.atmosphericWaterVaporMassKilograms + totalCondensedSurfaceWater;

        const double totalCarbonDioxide = atmosphere.mantleCarbonDioxideMassKilograms +
                                          atmosphere.crustCarbonateCarbonDioxideMassKilograms +
                                          atmosphere.atmosphericCarbonDioxideMassKilograms;
        const double releasableMantleCarbonDioxide =
            std::max(0.0, atmosphere.mantleCarbonDioxideMassKilograms -
                              totalCarbonDioxide * deepMantleCarbonDioxideRetentionFraction);

        const double totalNitrogen =
            atmosphere.mantleNitrogenMassKilograms + atmosphere.atmosphericNitrogenMassKilograms;
        const double releasableMantleNitrogen =
            std::max(0.0, atmosphere.mantleNitrogenMassKilograms - totalNitrogen * deepMantleNitrogenRetentionFraction);

        if (releasableMantleWater > 0.0 || releasableMantleCarbonDioxide > 0.0 || releasableMantleNitrogen > 0.0) {
            double equilibriumExsolvedWater = currentSurfaceWater;
            double equilibriumAtmosphericCarbonDioxide = atmosphere.atmosphericCarbonDioxideMassKilograms;
            double equilibriumAtmosphericNitrogen = atmosphere.atmosphericNitrogenMassKilograms;
            double unusedSilicateVapor = atmosphere.atmosphericSilicateVaporMassKilograms;
            solveCoupledDaltonMagmaOceanEquilibrium(
                releasableMantleWater + currentSurfaceWater,
                releasableMantleCarbonDioxide + atmosphere.atmosphericCarbonDioxideMassKilograms,
                releasableMantleNitrogen + atmosphere.atmosphericNitrogenMassKilograms, equilibratingMeltMass,
                meanSurfaceTemperatureKelvin, 0.0, atmosphere.atmosphericSilicateVaporMassKilograms, false,
                gravityMetersPerSecondSquared, surfaceArea, equilibriumExsolvedWater,
                equilibriumAtmosphericCarbonDioxide, equilibriumAtmosphericNitrogen, unusedSilicateVapor);

            const double exsolvedWater =
                std::clamp(equilibriumExsolvedWater - currentSurfaceWater, 0.0, releasableMantleWater);
            atmosphere.mantleWaterMassKilograms -= exsolvedWater;
            atmosphere.atmosphericWaterVaporMassKilograms += exsolvedWater;
            summary.magmaOceanDegassedWaterMassKilograms = exsolvedWater;

            const double exsolvedCarbonDioxide =
                std::clamp(equilibriumAtmosphericCarbonDioxide - atmosphere.atmosphericCarbonDioxideMassKilograms, 0.0,
                           releasableMantleCarbonDioxide);
            atmosphere.mantleCarbonDioxideMassKilograms -= exsolvedCarbonDioxide;
            atmosphere.atmosphericCarbonDioxideMassKilograms += exsolvedCarbonDioxide;
            summary.magmaOceanDegassedCarbonDioxideMassKilograms = exsolvedCarbonDioxide;

            const double exsolvedNitrogen =
                std::clamp(equilibriumAtmosphericNitrogen - atmosphere.atmosphericNitrogenMassKilograms, 0.0,
                           releasableMantleNitrogen);
            atmosphere.mantleNitrogenMassKilograms -= exsolvedNitrogen;
            atmosphere.atmosphericNitrogenMassKilograms += exsolvedNitrogen;
            summary.magmaOceanDegassedNitrogenMassKilograms = exsolvedNitrogen;
        }
    }

    // 2. Secular volcanic outgassing coupled to tectonic magma emplacement (Dasgupta & Hirschmann 2010; Plank &
    //    Manning 2019), including closed hydrothermal/volcanic return of subducted mantle salt to ocean reservoirs.
    const double volcanicMagmaMassKilograms = std::max(0.0, volcanicForcing.ridgeBasaltEmplacedKilograms) +
                                              std::max(0.0, volcanicForcing.decompressionMeltEmplacedKilograms) +
                                              std::max(0.0, volcanicForcing.arcFelsicProducedKilograms);
    if (volcanicMagmaMassKilograms > 0.0 && workingSurface.totalMantleMassKilograms > 0.0) {
        const double meltFractionOfMantle = volcanicMagmaMassKilograms / workingSurface.totalMantleMassKilograms;
        const double totalCondensedSurfaceWater =
            atmosphere.condensedSurfaceWaterMassKilograms + workingSurface.totalSpatialSurfaceWaterMassKilograms;
        const double totalWater = atmosphere.mantleWaterMassKilograms + atmosphere.atmosphericWaterVaporMassKilograms +
                                  totalCondensedSurfaceWater + workingSurface.totalCrustalPoreFluidMassKilograms;
        // Temperature- and mantle-mass-dependent deep-mantle / transition-zone nominally anhydrous mineral storage
        // inaccessible to shallow MORB/arc degassing (Dong et al. 2021; Bolfan-Casanova 2005; Hirschmann 2006, 2018).
        const double inaccessibleDeepMantleWaterMassKilograms = computeDeepMantleInaccessibleWaterStorageMassKilograms(
            workingSurface.totalMantleMassKilograms, totalWater, meanMantleTemperatureKelvin);
        const double accessibleUpperMantleWater =
            std::max(0.0, atmosphere.mantleWaterMassKilograms - inaccessibleDeepMantleWaterMassKilograms);
        const double outgassedWater =
            accessibleUpperMantleWater *
            (1.0 - std::exp(-meltFractionOfMantle *
                            (volcanicWaterDegassingFraction / (referenceVolcanicMeltFraction + 0.01))));
        const double outgassedCarbonDioxide =
            atmosphere.mantleCarbonDioxideMassKilograms *
            (1.0 - std::exp(-meltFractionOfMantle *
                            (volcanicCarbonDioxideDegassingFraction / (carbonDioxideIncipientMeltFraction + 0.0005))));
        const double outgassedNitrogen =
            atmosphere.mantleNitrogenMassKilograms *
            (1.0 - std::exp(-meltFractionOfMantle *
                            (volcanicNitrogenDegassingFraction / (referenceVolcanicMeltFraction + 0.001))));
        const double totalSaltInventory = atmosphere.mantleSaltMassKilograms +
                                          atmosphere.dissolvedSurfaceSaltMassKilograms +
                                          workingSurface.totalSpatialEvaporiteMassKilograms +
                                          workingSurface.totalCrustalPoreHaliteSoluteMassKilograms;
        const double releasableMantleSalt =
            std::max(0.0, atmosphere.mantleSaltMassKilograms - totalSaltInventory * deepMantleSaltRetentionFraction);
        const double outgassedSalt =
            releasableMantleSalt * (1.0 - std::exp(-meltFractionOfMantle * (volcanicSaltDegassingFraction /
                                                                            (referenceVolcanicMeltFraction + 0.01))));

        atmosphere.mantleWaterMassKilograms -= outgassedWater;
        atmosphere.atmosphericWaterVaporMassKilograms += outgassedWater;
        atmosphere.mantleCarbonDioxideMassKilograms -= outgassedCarbonDioxide;
        outgassingResult.stepCarbonDioxideSupplyKilograms += outgassedCarbonDioxide;
        atmosphere.mantleNitrogenMassKilograms -= outgassedNitrogen;
        atmosphere.atmosphericNitrogenMassKilograms += outgassedNitrogen;
        if (outgassedSalt > 0.0) {
            atmosphere.mantleSaltMassKilograms = std::max(0.0, atmosphere.mantleSaltMassKilograms - outgassedSalt);
            atmosphere.dissolvedSurfaceSaltMassKilograms += outgassedSalt;
            outgassingResult.volcanicOutgassedSaltKilograms = outgassedSalt;
        }

        summary.volcanicOutgassedWaterMassKilograms = outgassedWater;
        summary.volcanicOutgassedCarbonDioxideMassKilograms = outgassedCarbonDioxide;
        summary.volcanicOutgassedNitrogenMassKilograms = outgassedNitrogen;
    }

    // 3a-3b. Subduction carbonate/H2O/N2 recycling and geothermal regional metamorphic decarbonation.
    applySubductionAndMetamorphicVolatileRecycling(
        columns, workingSurface, volcanicForcing, volcanicMagmaMassKilograms, durationSeconds,
        gravityMetersPerSecondSquared, meanSurfaceTemperatureKelvin, meanMantleTemperatureKelvin,
        applySecularWeatheringAndEscape, outgassingResult, summary, workQueue);

    // 3c. Local horizon-resolved thermal/burial decarbonation and supercritical pore-fluid dehydration.
    if (applySecularWeatheringAndEscape) {
        applyLayeredThermalDecarbonationAndDehydration(columns, workingSurface, durationSeconds,
                                                       gravityMetersPerSecondSquared, outgassingResult, summary,
                                                       workQueue);
    }

    if (!applySecularWeatheringAndEscape && outgassingResult.stepCarbonDioxideSupplyKilograms > 0.0) {
        atmosphere.atmosphericCarbonDioxideMassKilograms += outgassingResult.stepCarbonDioxideSupplyKilograms;
        outgassingResult.stepCarbonDioxideSupplyKilograms = 0.0;
    }
    return outgassingResult;
}

} // namespace derivean::simulation::columnAtmosphere::detail
