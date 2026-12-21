// Cohesive planetary atmosphere & volatile step orchestrator (~366 lines): coordinates magma-ocean exsolution,
// tectonic volcanic outgassing, subduction carbonate recycling, surface thermal decarbonation, Dalton H2O/silicate
// phase transitions, coupled weathering, space escape, and conservative volatile-to-crust enthalpy closure.
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereWeathering.hpp"
#include "column-atmosphere/fn/MagmaOceanVolatileEquilibrium.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere {
namespace {

struct VaporPhaseEquilibriumDelta {
    double condensedWaterMassChangeKilograms = 0.0;
    double condensedSilicateRainMassKilograms = 0.0;
    double vaporizedSilicateMassKilograms = 0.0;
    bool crustBasaltMassChanged = false;
};

// Synchronizes H2O vapor <-> condensed surface water and silicate rock vapor <-> basalt crust to exact Dalton
// Clausius-Clapeyron coexistence at the supplied surface state.
VaporPhaseEquilibriumDelta equilibrateAtmosphericVaporPhases(planetColumns::PlanetColumns& columns,
                                                             const GlobalColumnSurfaceSummary& surface, double gravity,
                                                             core::WorkQueue* workQueue) {
    VaporPhaseEquilibriumDelta delta{};
    auto& atmosphere = columns.atmosphere;
    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double meanSurfaceTemperature = std::max(surface.meanSurfaceTemperatureKelvin, 10.0);

    // 1. H2O vapor <-> condensed surface water exact Dalton phase equilibrium (Wagner & Pruss 2002 / Murphy & Koop
    // 2005).
    {
        const double dryMass = atmosphere.atmosphericCarbonDioxideMassKilograms +
                               atmosphere.atmosphericNitrogenMassKilograms +
                               atmosphere.atmosphericSilicateVaporMassKilograms;
        const double dryMoles =
            (atmosphere.atmosphericCarbonDioxideMassKilograms / carbonDioxideMolarMassKilogramsPerMole) +
            (atmosphere.atmosphericNitrogenMassKilograms / nitrogenMolarMassKilogramsPerMole) +
            (atmosphere.atmosphericSilicateVaporMassKilograms / silicateVaporMolarMassKilogramsPerMole);
        const double dryPressurePascals = dryMass * (gravity / surfaceArea);
        const double waterSaturation = computeWaterSaturationVaporPressurePascals(meanSurfaceTemperature);
        if (std::isfinite(waterSaturation)) {
            const double columnFactor = computeWaterVaporColumnCompressionFactor(dryPressurePascals, waterSaturation);
            const double targetMaximumVaporMass = solveDaltonSaturatedWaterVaporMassKilograms(
                dryMass, dryMoles, columnFactor * waterSaturation, surfaceArea, gravity);
            if (atmosphere.atmosphericWaterVaporMassKilograms > targetMaximumVaporMass) {
                const double condensedMass = atmosphere.atmosphericWaterVaporMassKilograms - targetMaximumVaporMass;
                atmosphere.atmosphericWaterVaporMassKilograms = targetMaximumVaporMass;
                atmosphere.condensedSurfaceWaterMassKilograms += condensedMass;
                delta.condensedWaterMassChangeKilograms = condensedMass;
            } else if (atmosphere.condensedSurfaceWaterMassKilograms > 0.0) {
                const double evaporatedMass =
                    std::min(atmosphere.condensedSurfaceWaterMassKilograms,
                             targetMaximumVaporMass - atmosphere.atmosphericWaterVaporMassKilograms);
                atmosphere.condensedSurfaceWaterMassKilograms -= evaporatedMass;
                atmosphere.atmosphericWaterVaporMassKilograms += evaporatedMass;
                delta.condensedWaterMassChangeKilograms = -evaporatedMass;
            }
        } else if (atmosphere.condensedSurfaceWaterMassKilograms > 0.0) {
            const double evaporatedMass = atmosphere.condensedSurfaceWaterMassKilograms;
            atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
            atmosphere.atmosphericWaterVaporMassKilograms += evaporatedMass;
            delta.condensedWaterMassChangeKilograms = -evaporatedMass;
        }
    }

    // 2. Silicate rock-vapor exact Dalton equilibrium ("fiery rock rain", Stewart et al. 2019; Melosh 2007; Zahnle et
    // al. 2007).
    {
        const double silicateSaturationPressure = computeSilicateSaturationVaporPressurePascals(meanSurfaceTemperature);
        const double nonSilicateMass = atmosphere.atmosphericWaterVaporMassKilograms +
                                       atmosphere.atmosphericCarbonDioxideMassKilograms +
                                       atmosphere.atmosphericNitrogenMassKilograms;
        const double nonSilicateMoles =
            (atmosphere.atmosphericWaterVaporMassKilograms / waterMolarMassKilogramsPerMole) +
            (atmosphere.atmosphericCarbonDioxideMassKilograms / carbonDioxideMolarMassKilogramsPerMole) +
            (atmosphere.atmosphericNitrogenMassKilograms / nitrogenMolarMassKilogramsPerMole);
        const double desiredSilicateVaporMass = solveDaltonSpeciesMassForPartialPressureKilograms(
            nonSilicateMass, nonSilicateMoles, silicateVaporMolarMassKilogramsPerMole, silicateSaturationPressure,
            surfaceArea, gravity);
        const double totalBasaltAndVaporPool =
            surface.totalBasaltMassKilograms + atmosphere.atmosphericSilicateVaporMassKilograms;
        const double targetSilicateVaporMass =
            std::min(desiredSilicateVaporMass, maximumSilicateVaporCrustMassFraction * totalBasaltAndVaporPool);
        if (atmosphere.atmosphericSilicateVaporMassKilograms > targetSilicateVaporMass) {
            const double rainMass = atmosphere.atmosphericSilicateVaporMassKilograms - targetSilicateVaporMass;
            const double deposited = transferGlobalCrustBasaltMass(columns, rainMass, surface.totalSolidAngle,
                                                                   surface.totalBasaltMassKilograms, workQueue);
            atmosphere.atmosphericSilicateVaporMassKilograms =
                std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms - deposited);
            delta.condensedSilicateRainMassKilograms = deposited;
            delta.crustBasaltMassChanged = deposited > 0.0;
        } else if (targetSilicateVaporMass > atmosphere.atmosphericSilicateVaporMassKilograms &&
                   meanSurfaceTemperature > 2200.0 && surface.totalBasaltMassKilograms > 0.0) {
            const double vaporizeRequest = targetSilicateVaporMass - atmosphere.atmosphericSilicateVaporMassKilograms;
            const double signedDelta = transferGlobalCrustBasaltMass(columns, -vaporizeRequest, surface.totalSolidAngle,
                                                                     surface.totalBasaltMassKilograms, workQueue);
            const double actualVaporized = std::max(0.0, -signedDelta);
            atmosphere.atmosphericSilicateVaporMassKilograms += actualVaporized;
            delta.vaporizedSilicateMassKilograms = actualVaporized;
            delta.crustBasaltMassChanged = actualVaporized > 0.0;
        }
    }
    return delta;
}

double closeVolatileEnthalpyWithCrust(planetColumns::PlanetColumns& columns, const GlobalColumnSurfaceSummary& surface,
                                      bool crustBasaltMassChanged, core::WorkQueue* workQueue,
                                      double pendingAtmosphericCarbonDioxideKilograms = 0.0) {
    auto& atmosphere = columns.atmosphere;
    const double meanSurfaceTemperature = std::max(surface.meanSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);
    const double targetVolatileEnergy =
        computeVolatileReservoirTargetEnergyJoules(atmosphere, meanSurfaceTemperature, meanMantleTemperature) +
        std::max(0.0, pendingAtmosphericCarbonDioxideKilograms) * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
            meanSurfaceTemperature;
    const double rawEnergyIntoCrust = atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetVolatileEnergy;
    const double desiredEnergyIntoCrust =
        rawEnergyIntoCrust > 0.0
            ? std::min(rawEnergyIntoCrust, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12))
            : rawEnergyIntoCrust;
    if (std::abs(desiredEnergyIntoCrust) > 1.0) {
        const double actualEnergyIntoCrust = transferGlobalCrustThermalEnergy(
            columns, desiredEnergyIntoCrust, surface.totalSolidAngle, surface.totalCrustEnergyJoules, workQueue);
        atmosphere.volatileAndAtmosphereInternalEnergyJoules -= actualEnergyIntoCrust;
        return actualEnergyIntoCrust;
    }
    if (crustBasaltMassChanged) {
        const std::uint32_t count = columns.columnCount();
        const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
        planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    refreshColumnCrustTemperatureAfterEnergyTransfer(columns, index,
                                                                     columns.crustTemperatureKelvin[index]);
                }
            });
    }
    return 0.0;
}

} // namespace

ImpactAtmosphericErosionResult applyImpactAtmosphericErosion(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin, bool deferRadiativeRefresh) noexcept {
    return applyImpactAtmosphericErosionKernel(columns, projectileRadiusMeters, impactSpeedMetersPerSecond,
                                               escapeVelocityMetersPerSecond, availableKineticEnergyJoules,
                                               effectiveAtmosphereTemperatureKelvin, deferRadiativeRefresh);
}

std::expected<ColumnAtmosphereStepSummary, std::string> evolveColumnAtmosphere(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const columnTectonics::ColumnTectonicsStepSummary& tectonicsSummary, std::stop_token cancellation,
    core::WorkQueue* workQueue, bool applySecularWeatheringAndEscape) {
    ColumnAtmosphereStepSummary summary{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column atmosphere evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column atmosphere evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column atmosphere evolution cancelled");
    }
    if (!columns.parameters.enableAtmosphere) {
        return summary;
    }

    auto& atmosphere = columns.atmosphere;
    const GlobalColumnSurfaceSummary surface = summarizeGlobalSurfaceColumns(columns, workQueue);
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double meanSurfaceTemperature = std::max(surface.meanSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);

    // 1. Coupled Dalton magma-ocean crystallization exsolution (Elkins-Tanton 2008; Bower et al. 2019 Eq. 2).
    const double currentMagmaOceanFraction =
        computeEquilibratingMagmaOceanFraction(surface.meanSurfaceLiquidFraction, meanMantleTemperature);
    if (currentMagmaOceanFraction < atmosphere.minimumObservedMagmaOceanFraction) {
        atmosphere.minimumObservedMagmaOceanFraction = currentMagmaOceanFraction;
        const double equilibratingMeltMass =
            currentMagmaOceanFraction * std::max(surface.totalMantleMassKilograms, 0.0);

        const double totalWater = atmosphere.mantleWaterMassKilograms + atmosphere.atmosphericWaterVaporMassKilograms +
                                  atmosphere.condensedSurfaceWaterMassKilograms;
        const double releasableMantleWater =
            std::max(0.0, atmosphere.mantleWaterMassKilograms - totalWater * deepMantleWaterRetentionFraction);
        const double currentSurfaceWater =
            atmosphere.atmosphericWaterVaporMassKilograms + atmosphere.condensedSurfaceWaterMassKilograms;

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
                meanSurfaceTemperature, 0.0, atmosphere.atmosphericSilicateVaporMassKilograms, false, gravity,
                surfaceArea, equilibriumExsolvedWater, equilibriumAtmosphericCarbonDioxide,
                equilibriumAtmosphericNitrogen, unusedSilicateVapor);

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
    double stepCarbonDioxideSupplyKilograms = 0.0;
    const double volcanicMagmaMassKilograms = std::max(0.0, tectonicsSummary.ridgeBasaltEmplacedKilograms) +
                                              std::max(0.0, tectonicsSummary.decompressionMeltEmplacedKilograms) +
                                              std::max(0.0, tectonicsSummary.arcFelsicProducedKilograms);
    if (volcanicMagmaMassKilograms > 0.0 && surface.totalMantleMassKilograms > 0.0) {
        const double meltFractionOfMantle = volcanicMagmaMassKilograms / surface.totalMantleMassKilograms;
        const double outgassedWater =
            atmosphere.mantleWaterMassKilograms *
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
        stepCarbonDioxideSupplyKilograms += outgassedCarbonDioxide;
        atmosphere.mantleNitrogenMassKilograms -= outgassedNitrogen;
        atmosphere.atmosphericNitrogenMassKilograms += outgassedNitrogen;

        summary.volcanicOutgassedWaterMassKilograms = outgassedWater;
        summary.volcanicOutgassedCarbonDioxideMassKilograms = outgassedCarbonDioxide;
        summary.volcanicOutgassedNitrogenMassKilograms = outgassedNitrogen;
    }

    // 3a. Subduction oceanic-carbonate recycling (45% arc degassing, 55% deep mantle return; Plank & Manning 2019).
    if (atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0 &&
        tectonicsSummary.subductedBasaltRecycledKilograms > 0.0 && surface.totalBasaltMassKilograms > 0.0) {
        const double subductedRatio =
            tectonicsSummary.subductedBasaltRecycledKilograms / surface.totalBasaltMassKilograms;
        const double oceanicCarbonateShare =
            std::max(0.05, 1.0 - surface.continentalAreaFraction) * oceanicSubductableCarbonateFraction;
        const double recycledFraction = 1.0 - std::exp(-subductedRatio * oceanicCarbonateShare);
        const double recycledCarbonate = atmosphere.crustCarbonateCarbonDioxideMassKilograms * recycledFraction;
        if (recycledCarbonate > 0.0) {
            const double arcVolcanicReturn = recycledCarbonate * subductionCarbonateArcDecarbonationFraction;
            const double mantleReturn = recycledCarbonate - arcVolcanicReturn;
            atmosphere.crustCarbonateCarbonDioxideMassKilograms -= recycledCarbonate;
            stepCarbonDioxideSupplyKilograms += arcVolcanicReturn;
            atmosphere.mantleCarbonDioxideMassKilograms += mantleReturn;
            summary.subductedCarbonateRecycledMassKilograms = recycledCarbonate;
        }
    }

    // 3b. Surface thermal decarbonation (CaCO3 -> CaO + CO2 above 950 K): strictly 100% released into the atmosphere
    // (0% into deep mantle) and gated on secular step execution so Strang phase-sync calls never double-count duration.
    if (applySecularWeatheringAndEscape && atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0 &&
        meanSurfaceTemperature > carbonateThermalDecarbonationTemperatureKelvin) {
        const double thermalRatePerSecond =
            smoothStep(carbonateThermalDecarbonationTemperatureKelvin, 1300.0, meanSurfaceTemperature) /
            (1.0e5 * chronology::secondsPerJulianYear);
        const double decarbonatedFraction = 1.0 - std::exp(-thermalRatePerSecond * durationSeconds);
        const double thermalCarbonDioxide = atmosphere.crustCarbonateCarbonDioxideMassKilograms * decarbonatedFraction;
        if (thermalCarbonDioxide > 0.0) {
            atmosphere.crustCarbonateCarbonDioxideMassKilograms -= thermalCarbonDioxide;
            stepCarbonDioxideSupplyKilograms += thermalCarbonDioxide;
            summary.thermallyDecarbonatedMassKilograms += thermalCarbonDioxide;
        }
    }

    // When secular weathering is disabled (Strang phase sync), commit any degassed CO2 immediately so pre-closure
    // Dalton equilibrium and volatile enthalpy see the complete gas column without temporary in-flight mass.
    if (!applySecularWeatheringAndEscape && stepCarbonDioxideSupplyKilograms > 0.0) {
        atmosphere.atmosphericCarbonDioxideMassKilograms += stepCarbonDioxideSupplyKilograms;
        stepCarbonDioxideSupplyKilograms = 0.0;
    }

    // 4 & 5. Pre-escape Dalton H2O/silicate phase equilibration so weathering and space escape act on true gas phases.
    bool columnsMutatedInPrePhase = false;
    {
        const VaporPhaseEquilibriumDelta preDelta =
            equilibrateAtmosphericVaporPhases(columns, surface, gravity, workQueue);
        summary.condensedWaterMassChangeKilograms += preDelta.condensedWaterMassChangeKilograms;
        summary.condensedSilicateRainMassKilograms += preDelta.condensedSilicateRainMassKilograms;
        summary.vaporizedSilicateMassKilograms += preDelta.vaporizedSilicateMassKilograms;
        const double preTransferredEnergy = closeVolatileEnthalpyWithCrust(
            columns, surface, preDelta.crustBasaltMassChanged, workQueue, stepCarbonDioxideSupplyKilograms);
        columnsMutatedInPrePhase = preDelta.crustBasaltMassChanged || std::abs(preTransferredEnergy) > 0.0;
    }

    // 6. Coupled carbonate-silicate weathering thermostat & 7. Secular atmospheric escape to space.
    // Neither weathering nor space escape mutates column arrays, so postPhaseSurface remains valid directly into
    // step 8.
    GlobalColumnSurfaceSummary updatedSurface =
        columnsMutatedInPrePhase ? summarizeGlobalSurfaceColumns(columns, workQueue) : surface;
    if (applySecularWeatheringAndEscape) {
        summary.weatheredCarbonDioxideMassKilograms = solveCoupledCarbonateSilicateWeathering(
            columns, updatedSurface, interval, stepCarbonDioxideSupplyKilograms);
        summary.spaceEscapedMassKilograms = applySecularAtmosphericEscape(columns, updatedSurface, interval);
    }

    // 8. Self-consistent coupled phase + enthalpy fixed-point closure so committed gas partial pressures and stored
    //    volatile internal energy match the final post-latent-heat surface temperature without lag.
    for (int closureIteration = 0; closureIteration < 5; ++closureIteration) {
        const VaporPhaseEquilibriumDelta phaseDelta =
            equilibrateAtmosphericVaporPhases(columns, updatedSurface, gravity, workQueue);
        summary.condensedWaterMassChangeKilograms += phaseDelta.condensedWaterMassChangeKilograms;
        summary.condensedSilicateRainMassKilograms += phaseDelta.condensedSilicateRainMassKilograms;
        summary.vaporizedSilicateMassKilograms += phaseDelta.vaporizedSilicateMassKilograms;
        const double transferredEnergy =
            closeVolatileEnthalpyWithCrust(columns, updatedSurface, phaseDelta.crustBasaltMassChanged, workQueue);
        const bool columnsMutated = phaseDelta.crustBasaltMassChanged || std::abs(transferredEnergy) > 0.0;
        if (columnsMutated) {
            updatedSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
        }
        const double phaseMassMoved = std::abs(phaseDelta.condensedWaterMassChangeKilograms) +
                                      phaseDelta.condensedSilicateRainMassKilograms +
                                      phaseDelta.vaporizedSilicateMassKilograms;
        const double targetVolatileEnergy = computeVolatileReservoirTargetEnergyJoules(
            atmosphere, std::max(updatedSurface.meanSurfaceTemperatureKelvin, 10.0),
            std::max(updatedSurface.meanMantleTemperatureKelvin, 10.0));
        const double residualEnergy =
            std::abs(atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetVolatileEnergy);
        if (!columnsMutated ||
            (phaseMassMoved <= 1.0e-12 * std::max(atmosphere.totalPlanetaryVolatileMassKilograms(), 1.0) &&
             std::abs(transferredEnergy) <= 1.0e-10 * std::max(targetVolatileEnergy, 1.0) &&
             residualEnergy <= 1.0e-9 * std::max(targetVolatileEnergy, 1.0))) {
            break;
        }
    }

    refreshDerivedAtmosphereState(atmosphere, gravity, updatedSurface.totalSurfaceAreaSquareMeters,
                                  updatedSurface.meanSurfaceTemperatureKelvin, updatedSurface.meanBareBondAlbedo);
    return summary;
}

} // namespace derivean::simulation::columnAtmosphere
