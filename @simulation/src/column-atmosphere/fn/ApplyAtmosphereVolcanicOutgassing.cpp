// Cohesive magma-ocean exsolution, volcanic outgassing, and subduction volatile recycling (413 lines): couples
// Dalton magma-ocean crystallization, ridge/arc volcanic degassing, oceanic carbonate recycling, hydrated-slab H2O &
// sedimentary N2 deep-mantle regassing, metamorphic decarbonation, and surface thermal decarbonation.
#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/MagmaOceanVolatileEquilibrium.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyThermalAndDiagenesis.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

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
    // Manning 2019). Volcanic + arc CO2 supply feeds directly into the coupled source-sink weathering ODE when active.
    const double volcanicMagmaMassKilograms = std::max(0.0, volcanicForcing.ridgeBasaltEmplacedKilograms) +
                                              std::max(0.0, volcanicForcing.decompressionMeltEmplacedKilograms) +
                                              std::max(0.0, volcanicForcing.arcFelsicProducedKilograms);
    if (volcanicMagmaMassKilograms > 0.0 && workingSurface.totalMantleMassKilograms > 0.0) {
        const double meltFractionOfMantle = volcanicMagmaMassKilograms / workingSurface.totalMantleMassKilograms;
        const double totalCondensedSurfaceWater =
            atmosphere.condensedSurfaceWaterMassKilograms + workingSurface.totalSpatialSurfaceWaterMassKilograms;
        const double totalWater = atmosphere.mantleWaterMassKilograms + atmosphere.atmosphericWaterVaporMassKilograms +
                                  totalCondensedSurfaceWater + workingSurface.totalCrustalPoreFluidMassKilograms;
        // Retain the inaccessible deep lower-mantle mineral water floor (~20% of bulk H2O, ~110 ppm in bridgmanite /
        // ferropericlase; Hirschmann 2006, 2018; Bolfan-Casanova 2005) during secular volcanic outgassing while
        // allowing the upper mantle and 410-660 km transition zone to exchange dynamically with subduction regassing,
        // maintaining Earth-like ~1 ocean mass (~200 ppm) mantle storage and ~2.7 km surface oceans without either
        // Archean over-degassing flood or late-Proterozoic subduction desiccation.
        constexpr double lowerMantleInaccessibleWaterRetentionFraction = 0.20;
        const double accessibleUpperMantleWater = std::max(
            0.0, atmosphere.mantleWaterMassKilograms - totalWater * lowerMantleInaccessibleWaterRetentionFraction);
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

        atmosphere.mantleWaterMassKilograms -= outgassedWater;
        atmosphere.atmosphericWaterVaporMassKilograms += outgassedWater;
        atmosphere.mantleCarbonDioxideMassKilograms -= outgassedCarbonDioxide;
        outgassingResult.stepCarbonDioxideSupplyKilograms += outgassedCarbonDioxide;
        atmosphere.mantleNitrogenMassKilograms -= outgassedNitrogen;
        atmosphere.atmosphericNitrogenMassKilograms += outgassedNitrogen;

        summary.volcanicOutgassedWaterMassKilograms = outgassedWater;
        summary.volcanicOutgassedCarbonDioxideMassKilograms = outgassedCarbonDioxide;
        summary.volcanicOutgassedNitrogenMassKilograms = outgassedNitrogen;
    }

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

    // 3a-ii. Subduction regassing of H2O (serpentinized oceanic crust/mantle surviving past arc dehydration; Rupke et
    //        al. 2004; Hirschmann 2006; van Keken et al. 2011) and N2 (subducted ammonium in altered oceanic crust and
    //        seafloor sediments; Busigny et al. 2011; Johnson & Goldblatt 2015) into the deep mantle, gated smoothly by
    //        active planetary surface hydration and strictly conserving planetary H2O, N2, and fusion/mantle enthalpy.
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

            // Hydrated slab H2O return: withdraw from condensed buffer first, then spatial oceans.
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

            // Sedimentary/altered-crust N2 return: scaled by Dalton mole-fraction N2 partial pressure.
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
    //     2001; Berner 2004; Foley 2015; Krissansen-Totton et al. 2018; Plank & Manning 2019): smoothly gated by
    //     active tectonic crustal turnover above resolved subduction-arc recycling so stagnant/zero-tectonic controls
    //     remain exact zero while mobile-lid planets converge across coarse and fine grids without step-function jumps.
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

    // 3c. Local horizon-resolved thermal/burial decarbonation (Harker & Tuttle 1956; Kerrick & Connolly 2001) and
    //     supercritical pore-fluid dehydration: evaluates each column's layered geotherm and local molten crust contact
    //     independently of global mean T_surf, eliminating molten-crust carbonate pileups while preserving zero
    //     decarbonation in cool stagnant columns.
    if (applySecularWeatheringAndEscape &&
        (atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0 ||
         workingSurface.totalCrustalPoreFluidMassKilograms > 0.0) &&
        columns.grid && columns.columnCount() > 0U) {
        const std::uint32_t cellCount = columns.columnCount();
        const auto& grid = *columns.grid;
        const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
        const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
        planetColumns::DeterministicChunkBuffer<double> chunkDecarbonatedBuffer(chunkCount, 0.0);
        planetColumns::DeterministicChunkBuffer<double> chunkDehydratedBuffer(chunkCount, 0.0);
        double* chunkDecarbonatedPointer = chunkDecarbonatedBuffer.data();
        double* chunkDehydratedPointer = chunkDehydratedBuffer.data();

        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localDecarbonated{};
                world::CompensatedSum localDehydrated{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    if (!(columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] > 0.0) &&
                        !(columns.crustalPoreFluidMassKilograms[columnIndex] > 0.0)) {
                        continue;
                    }
                    const double surfaceAccessibleLiquidFraction =
                        planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                            columns.surfaceTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex],
                            columns.lithosphereThicknessMeters[columnIndex]);
                    const auto result = columnStratigraphy::evolveSingleColumnLayeredDecarbonationAndDehydration(
                        columns.stratigraphy, columnIndex, columns.surfaceTemperatureKelvin[columnIndex],
                        columns.crustTemperatureKelvin[columnIndex], surfaceAccessibleLiquidFraction,
                        columns.basalHeatFluxWattsPerSquareMeter[columnIndex], gravityMetersPerSecondSquared,
                        durationSeconds, columns.mantleTemperatureKelvin[columnIndex],
                        columns.lithosphereThicknessMeters[columnIndex]);
                    if (result.decarbonatedCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0 ||
                        result.dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
                        const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                        const double previousCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex];
                        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
                        if (previousCarbonate > 0.0) {
                            const double retentionScale = std::clamp(
                                columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] / previousCarbonate, 0.0,
                                1.0);
                            columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] = std::min(
                                columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex],
                                columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] * retentionScale);
                        }
                        if (result.decarbonatedCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0) {
                            world::accumulate(localDecarbonated,
                                              result.decarbonatedCarbonDioxideMassPerAreaKilogramsPerSquareMeter *
                                                  cellArea);
                        }
                        if (result.dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0) {
                            world::accumulate(localDehydrated,
                                              result.dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter * cellArea);
                        }
                    }
                }
                chunkDecarbonatedPointer[chunkIndex] = world::combined(localDecarbonated);
                chunkDehydratedPointer[chunkIndex] = world::combined(localDehydrated);
            });

        const double totalLocalDecarbonated =
            planetColumns::sumDeterministicChunkTotals(chunkDecarbonatedBuffer.span());
        if (totalLocalDecarbonated > 0.0) {
            const double actualDecarbonated =
                std::min(atmosphere.crustCarbonateCarbonDioxideMassKilograms, totalLocalDecarbonated);
            atmosphere.crustCarbonateCarbonDioxideMassKilograms =
                std::max(0.0, atmosphere.crustCarbonateCarbonDioxideMassKilograms - actualDecarbonated);
            outgassingResult.stepCarbonDioxideSupplyKilograms += actualDecarbonated;
            summary.thermallyDecarbonatedMassKilograms += actualDecarbonated;
            outgassingResult.alreadyAppliedSpatialThermalDecarbonationKilograms += actualDecarbonated;
        }
        const double totalLocalDehydrated = planetColumns::sumDeterministicChunkTotals(chunkDehydratedBuffer.span());
        if (totalLocalDehydrated > 0.0) {
            atmosphere.condensedSurfaceWaterMassKilograms += totalLocalDehydrated;
            workingSurface.totalCrustalPoreFluidMassKilograms =
                std::max(0.0, workingSurface.totalCrustalPoreFluidMassKilograms - totalLocalDehydrated);
        }
    }

    // When secular weathering is disabled (Strang phase sync), commit any degassed CO2 immediately so pre-closure
    // Dalton equilibrium and volatile enthalpy see the complete gas column without temporary in-flight mass.
    if (!applySecularWeatheringAndEscape && outgassingResult.stepCarbonDioxideSupplyKilograms > 0.0) {
        atmosphere.atmosphericCarbonDioxideMassKilograms += outgassingResult.stepCarbonDioxideSupplyKilograms;
        outgassingResult.stepCarbonDioxideSupplyKilograms = 0.0;
    }

    return outgassingResult;
}

} // namespace derivean::simulation::columnAtmosphere::detail
