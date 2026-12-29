#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

void applySubductionAndMetamorphicVolatileRecycling(
    planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
    const VolcanicAtmosphereForcing& volcanicForcing, double volcanicMagmaMassKilograms, double durationSeconds,
    double gravityMetersPerSecondSquared, double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin,
    bool applySecularWeatheringAndEscape, AtmosphereOutgassingStepResult& outgassingResult,
    ColumnAtmosphereStepSummary& summary, core::WorkQueue* workQueue) {
    auto& atmosphere = columns.atmosphere;
    const double surfaceArea = workingSurface.totalSurfaceAreaSquareMeters;

    // 3a. Subduction oceanic-carbonate recycling (45% arc degassing, 55% deep mantle return; Plank & Manning 2019):
    //     honors actual local horizon carbonate already recycled by column-tectonics subduction/delamination first
    //     without double withdrawal, then applies any residual bulk slab recycling target cleanly.
    double resolvedArcDecarbonationRatePerYear = 0.0;
    const double durationYears = durationSeconds / chronology::secondsPerJulianYear;
    const double locallyRecycledCarbonate =
        std::min(std::max(0.0, volcanicForcing.locallyRecycledCarbonateCarbonDioxideKilograms),
                 std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms));
    if (locallyRecycledCarbonate > 0.0) {
        const double localArcReturn = locallyRecycledCarbonate * subductionCarbonateArcDecarbonationFraction;
        const double localMantleReturn = locallyRecycledCarbonate - localArcReturn;
        atmosphere.atmosphericCarbonDioxideMassKilograms =
            std::max(0.0, atmosphere.atmosphericCarbonDioxideMassKilograms - localMantleReturn);
        atmosphere.mantleCarbonDioxideMassKilograms += localMantleReturn;
        outgassingResult.subductedMantleReturnCarbonDioxideKilograms += localMantleReturn;
        outgassingResult.alreadyAppliedSpatialSubductionCarbonateKilograms += locallyRecycledCarbonate;
        summary.subductedCarbonateRecycledMassKilograms += locallyRecycledCarbonate;
        if (durationYears > 0.0 &&
            (atmosphere.crustCarbonateCarbonDioxideMassKilograms + locallyRecycledCarbonate) > 0.0) {
            resolvedArcDecarbonationRatePerYear +=
                localArcReturn /
                ((atmosphere.crustCarbonateCarbonDioxideMassKilograms + locallyRecycledCarbonate) * durationYears);
        }
    }
    if (atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0 &&
        volcanicForcing.subductedBasaltRecycledKilograms > 0.0 && workingSurface.totalBasaltMassKilograms > 0.0) {
        const double subductedRatio =
            volcanicForcing.subductedBasaltRecycledKilograms / workingSurface.totalBasaltMassKilograms;
        const double oceanicCarbonateShare =
            std::max(0.05, 1.0 - workingSurface.continentalAreaFraction) * oceanicSubductableCarbonateFraction;
        const double recycledFraction = 1.0 - std::exp(-subductedRatio * oceanicCarbonateShare);
        const double totalPreSubductionCarbonate =
            atmosphere.crustCarbonateCarbonDioxideMassKilograms + locallyRecycledCarbonate;
        const double desiredTotalRecycled = totalPreSubductionCarbonate * recycledFraction;
        const double residualRecycledCarbonate =
            std::min(atmosphere.crustCarbonateCarbonDioxideMassKilograms,
                     std::max(0.0, desiredTotalRecycled - locallyRecycledCarbonate));
        if (residualRecycledCarbonate > 0.0) {
            const double arcVolcanicReturn = residualRecycledCarbonate * subductionCarbonateArcDecarbonationFraction;
            const double mantleReturn = residualRecycledCarbonate - arcVolcanicReturn;
            atmosphere.crustCarbonateCarbonDioxideMassKilograms -= residualRecycledCarbonate;
            outgassingResult.stepCarbonDioxideSupplyKilograms += arcVolcanicReturn;
            atmosphere.mantleCarbonDioxideMassKilograms += mantleReturn;
            outgassingResult.subductedMantleReturnCarbonDioxideKilograms += mantleReturn;
            summary.subductedCarbonateRecycledMassKilograms += residualRecycledCarbonate;
        }
        if (durationYears > 0.0) {
            resolvedArcDecarbonationRatePerYear = std::max(
                resolvedArcDecarbonationRatePerYear,
                (subductedRatio * oceanicCarbonateShare * subductionCarbonateArcDecarbonationFraction) / durationYears);
        }
    }

    // 3a-ii. Subduction regassing of H2O (Rupke et al. 2004; Hirschmann 2006; van Keken et al. 2011) and N2 (Busigny et
    //        al. 2011; Johnson & Goldblatt 2015) into the deep mantle, gated smoothly by planetary surface hydration.
    if (volcanicForcing.subductedBasaltRecycledKilograms > 0.0) {
        const double availableSurfaceWaterKilograms =
            std::max(0.0, atmosphere.condensedSurfaceWaterMassKilograms) +
            std::max(0.0, workingSurface.totalSpatialSurfaceWaterMassKilograms);
        const double surfaceHydrationFraction =
            availableSurfaceWaterKilograms > 0.0
                ? planetColumns::computePlanetarySurfaceHydrationFraction(
                      columns, meanSurfaceTemperatureKelvin, workingSurface.totalSpatialSurfaceWaterMassKilograms)
                : 0.0;
        if (surfaceHydrationFraction > 0.0) {
            const double slabThermalRetentionFactor =
                std::exp(-std::max(0.0, meanMantleTemperatureKelvin - slabDehydrationReferenceMantleTemperatureKelvin) /
                         slabDehydrationTemperatureScaleKelvin);
            const double hydratedSubductedBasaltKilograms = volcanicForcing.subductedBasaltRecycledKilograms *
                                                            surfaceHydrationFraction * slabThermalRetentionFactor;

            if (availableSurfaceWaterKilograms > 0.0) {
                const double rawDesiredWaterRegassing =
                    hydratedSubductedBasaltKilograms * subductedBasaltDeepMantleWaterMassFraction;
                const double maximumWaterDrawdown =
                    maximumStepSubductionSurfaceWaterDrawdownFraction * availableSurfaceWaterKilograms;
                const double targetWaterRegassing =
                    maximumWaterDrawdown *
                    (-std::expm1(-rawDesiredWaterRegassing / std::max(maximumWaterDrawdown, 1.0)));
                const double fromBuffer =
                    std::min(std::max(0.0, atmosphere.condensedSurfaceWaterMassKilograms), targetWaterRegassing);
                atmosphere.condensedSurfaceWaterMassKilograms -= fromBuffer;
                const double remainingFromSpatial = targetWaterRegassing - fromBuffer;
                double fromSpatial = 0.0;
                if (remainingFromSpatial > 0.0 && workingSurface.totalSpatialSurfaceWaterMassKilograms > 0.0) {
                    std::vector<double> lostIcePerColumn;
                    fromSpatial = columnHydrosphere::withdrawSpatialSurfaceWaterMassKilograms(
                        columns, remainingFromSpatial, workQueue, nullptr, &lostIcePerColumn);
                    bool anyLostIce = false;
                    for (double& lostIceMass : lostIcePerColumn) {
                        if (lostIceMass > 0.0) {
                            lostIceMass *= -waterLatentHeatOfFusionJoulesPerKilogram;
                            anyLostIce = true;
                        }
                    }
                    if (anyLostIce) {
                        const double actualMeltEnergyIntoCrust =
                            transferLocalColumnCrustThermalEnergy(columns, lostIcePerColumn, workQueue);
                        atmosphere.volatileAndAtmosphereInternalEnergyJoules -= actualMeltEnergyIntoCrust;
                    }
                    workingSurface.totalSpatialSurfaceWaterMassKilograms =
                        columnHydrosphere::sumTotalSpatialSurfaceWaterEquivalentMassKilograms(columns, workQueue);
                    workingSurface.totalSpatialSurfaceIceMassKilograms =
                        columnHydrosphere::sumSpatialSurfaceIceMassKilograms(columns, workQueue);
                }
                const double totalRegassedWater = fromBuffer + fromSpatial;
                if (totalRegassedWater > 0.0) {
                    atmosphere.mantleWaterMassKilograms += totalRegassedWater;
                    outgassingResult.subductedMantleReturnWaterKilograms = totalRegassedWater;
                    summary.subductedWaterRegassedMassKilograms = totalRegassedWater;
                }
            }

            if (atmosphere.atmosphericNitrogenMassKilograms > 0.0 && surfaceArea > 0.0) {
                const double nitrogenPartialPressurePascals = computeSpeciesPartialPressurePascals(
                    atmosphere, atmosphere.atmosphericNitrogenMassKilograms, nitrogenMolarMassKilogramsPerMole,
                    surfaceArea, gravityMetersPerSecondSquared);
                const double pressureSaturationFactor =
                    (2.0 * nitrogenPartialPressurePascals) /
                    (nitrogenPartialPressurePascals + nitrogenSubductionReferencePartialPressurePascals);
                const double desiredNitrogenRegassing = hydratedSubductedBasaltKilograms *
                                                        subductedBasaltDeepMantleNitrogenMassFraction *
                                                        pressureSaturationFactor;
                const double regassedNitrogen =
                    atmosphere.atmosphericNitrogenMassKilograms *
                    (-std::expm1(-desiredNitrogenRegassing /
                                 std::max(atmosphere.atmosphericNitrogenMassKilograms, 1.0)));
                if (regassedNitrogen > 0.0) {
                    atmosphere.atmosphericNitrogenMassKilograms -= regassedNitrogen;
                    atmosphere.mantleNitrogenMassKilograms += regassedNitrogen;
                    outgassingResult.subductedMantleReturnNitrogenKilograms = regassedNitrogen;
                    summary.subductedNitrogenRegassedMassKilograms = regassedNitrogen;
                }
            }
        }
    }

    // 3b. Geothermal regional/burial metamorphic carbonate decarbonation (CaCO3 + SiO2 -> CaSiO3 + CO2; Sleep & Zahnle
    //     2001; Berner 2004; Foley 2015; Krissansen-Totton et al. 2018; Plank & Manning 2019).
    const double tectonicTurnoverMassKilograms =
        volcanicMagmaMassKilograms + std::max(0.0, volcanicForcing.subductedBasaltRecycledKilograms);
    if (applySecularWeatheringAndEscape && tectonicTurnoverMassKilograms > 0.0 && durationYears > 0.0 &&
        atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0 &&
        workingSurface.meanBasalHeatFluxWattsPerSquareMeter > 0.0) {
        const double areaScale = workingSurface.totalSurfaceAreaSquareMeters / earthReferenceSurfaceAreaSquareMeters;
        const double tectonicTurnoverRateKilogramsPerYear = tectonicTurnoverMassKilograms / durationYears;
        const double halfSaturationRate =
            referenceTectonicTurnoverHalfSaturationKilogramsPerYear * std::max(areaScale, 1.0e-6);
        const double tectonicActivityFactor =
            tectonicTurnoverRateKilogramsPerYear / (tectonicTurnoverRateKilogramsPerYear + halfSaturationRate);
        const double heatFluxRatio = workingSurface.meanBasalHeatFluxWattsPerSquareMeter /
                                     referenceModernGeothermalBasalHeatFluxWattsPerSquareMeter;
        const double scaledHeatFluxFactor =
            std::min(std::pow(std::max(heatFluxRatio, 0.0), metamorphicDecarbonationHeatFluxExponent),
                     maximumMetamorphicDecarbonationHeatFluxScale);
        const double targetMetamorphicRatePerYear =
            referenceMetamorphicCarbonateDecarbonationRatePerYear * scaledHeatFluxFactor * tectonicActivityFactor;
        const double residualMetamorphicRatePerYear =
            std::max(0.0, targetMetamorphicRatePerYear - resolvedArcDecarbonationRatePerYear);
        if (residualMetamorphicRatePerYear > 0.0) {
            const double metamorphicFraction =
                1.0 - std::exp(-std::min(residualMetamorphicRatePerYear * durationYears, 60.0));
            const double metamorphicCarbonDioxide =
                atmosphere.crustCarbonateCarbonDioxideMassKilograms * metamorphicFraction;
            if (metamorphicCarbonDioxide > 0.0) {
                atmosphere.crustCarbonateCarbonDioxideMassKilograms -= metamorphicCarbonDioxide;
                outgassingResult.stepCarbonDioxideSupplyKilograms += metamorphicCarbonDioxide;
                outgassingResult.metamorphicDecarbonatedMassKilograms = metamorphicCarbonDioxide;
            }
        }
    }
}

} // namespace derivean::simulation::columnAtmosphere::detail
