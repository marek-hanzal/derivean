// Cohesive planetary atmosphere & volatile step orchestrator (600 lines): coordinates magma-ocean exsolution,
// tectonic volcanic outgassing, subduction carbonate recycling, surface thermal decarbonation, conservative mantle-
// volatile vs crust-volatile enthalpy routing, oscillation-free coupled Dalton H2O/silicate phase & surface-skin
// equilibrium closure, coupled weathering, and space escape.
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereWeathering.hpp"
#include "column-atmosphere/fn/MagmaOceanVolatileEquilibrium.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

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

// Solves the strictly monotonic 1D coupled crust-plus-volatile phase-equilibrium energy balance
//   C_crust * (T_s* - T_s0) + deltaBasalt(T_s*) * h_crust(T_c0) + E_vol_target(phase(T_s*), T_s*, T_m) == E_vol_stored
// via bracketed bisection over [10, 6000] K so surface condensation/evaporation latent heat buffers
// surfaceTemperatureKelvin smoothly along Clausius-Clapeyron saturation curves without 2-cycle fixed-point oscillation.
[[nodiscard]] double solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(
    const PlanetAtmosphereState& atmosphere, const GlobalColumnSurfaceSummary& surface, double gravity,
    double pendingAtmosphericCarbonDioxideKilograms = 0.0) noexcept {
    const double initialSurfaceTemperature = std::clamp(surface.meanSurfaceTemperatureKelvin, 10.0, 6000.0);
    const double crustHeatCapacity = surface.totalCrustHeatCapacityJoulesPerKelvin;
    if (!(crustHeatCapacity > 0.0)) {
        return initialSurfaceTemperature;
    }

    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);
    const double referenceCrustSpecificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
        std::max(surface.meanCrustTemperatureKelvin, 10.0), 0.0, 0.0);
    const double clampedPendingCarbonDioxide = std::max(0.0, pendingAtmosphericCarbonDioxideKilograms);
    const double storedVolatileEnergy = atmosphere.volatileAndAtmosphereInternalEnergyJoules;

    const auto evaluateCoupledEnergyResidualJoules = [&](double candidateTemperatureKelvin) noexcept {
        const double clampedCandidate = std::clamp(candidateTemperatureKelvin, 10.0, 6000.0);
        PlanetAtmosphereState trialAtmosphere = atmosphere;

        // 1. H2O vapor <-> condensed surface water Dalton saturation at candidate temperature.
        {
            const double dryMass = trialAtmosphere.atmosphericCarbonDioxideMassKilograms +
                                   trialAtmosphere.atmosphericNitrogenMassKilograms +
                                   trialAtmosphere.atmosphericSilicateVaporMassKilograms;
            const double dryMoles =
                (trialAtmosphere.atmosphericCarbonDioxideMassKilograms / carbonDioxideMolarMassKilogramsPerMole) +
                (trialAtmosphere.atmosphericNitrogenMassKilograms / nitrogenMolarMassKilogramsPerMole) +
                (trialAtmosphere.atmosphericSilicateVaporMassKilograms / silicateVaporMolarMassKilogramsPerMole);
            const double dryPressurePascals = dryMass * (gravity / surfaceArea);
            const double waterSaturation = computeWaterSaturationVaporPressurePascals(clampedCandidate);
            const double totalSurfaceWater =
                trialAtmosphere.atmosphericWaterVaporMassKilograms + trialAtmosphere.condensedSurfaceWaterMassKilograms;
            if (std::isfinite(waterSaturation)) {
                const double columnFactor =
                    computeWaterVaporColumnCompressionFactor(dryPressurePascals, waterSaturation);
                const double targetMaximumVaporMass = solveDaltonSaturatedWaterVaporMassKilograms(
                    dryMass, dryMoles, columnFactor * waterSaturation, surfaceArea, gravity);
                const double targetVaporMass =
                    (trialAtmosphere.condensedSurfaceWaterMassKilograms > 0.0)
                        ? std::min(totalSurfaceWater, targetMaximumVaporMass)
                        : std::min(trialAtmosphere.atmosphericWaterVaporMassKilograms, targetMaximumVaporMass);
                trialAtmosphere.atmosphericWaterVaporMassKilograms = targetVaporMass;
                trialAtmosphere.condensedSurfaceWaterMassKilograms = std::max(0.0, totalSurfaceWater - targetVaporMass);
            } else if (trialAtmosphere.condensedSurfaceWaterMassKilograms > 0.0) {
                trialAtmosphere.atmosphericWaterVaporMassKilograms = totalSurfaceWater;
                trialAtmosphere.condensedSurfaceWaterMassKilograms = 0.0;
            }
        }

        // 2. Silicate rock-vapor <-> basalt crust Dalton equilibrium at candidate temperature.
        double signedBasaltMassDeltaKilograms = 0.0;
        {
            const double silicateSaturationPressure = computeSilicateSaturationVaporPressurePascals(clampedCandidate);
            const double nonSilicateMass = trialAtmosphere.atmosphericWaterVaporMassKilograms +
                                           trialAtmosphere.atmosphericCarbonDioxideMassKilograms +
                                           trialAtmosphere.atmosphericNitrogenMassKilograms;
            const double nonSilicateMoles =
                (trialAtmosphere.atmosphericWaterVaporMassKilograms / waterMolarMassKilogramsPerMole) +
                (trialAtmosphere.atmosphericCarbonDioxideMassKilograms / carbonDioxideMolarMassKilogramsPerMole) +
                (trialAtmosphere.atmosphericNitrogenMassKilograms / nitrogenMolarMassKilogramsPerMole);
            const double desiredSilicateVaporMass = solveDaltonSpeciesMassForPartialPressureKilograms(
                nonSilicateMass, nonSilicateMoles, silicateVaporMolarMassKilogramsPerMole, silicateSaturationPressure,
                surfaceArea, gravity);
            const double totalBasaltAndVaporPool =
                surface.totalBasaltMassKilograms + trialAtmosphere.atmosphericSilicateVaporMassKilograms;
            const double targetSilicateVaporMass =
                std::min(desiredSilicateVaporMass, maximumSilicateVaporCrustMassFraction * totalBasaltAndVaporPool);
            if (trialAtmosphere.atmosphericSilicateVaporMassKilograms > targetSilicateVaporMass) {
                const double rainMass = trialAtmosphere.atmosphericSilicateVaporMassKilograms - targetSilicateVaporMass;
                trialAtmosphere.atmosphericSilicateVaporMassKilograms = targetSilicateVaporMass;
                signedBasaltMassDeltaKilograms = rainMass;
            } else if (targetSilicateVaporMass > trialAtmosphere.atmosphericSilicateVaporMassKilograms &&
                       clampedCandidate > 2200.0 && surface.totalBasaltMassKilograms > 0.0) {
                const double vaporizeRequest =
                    targetSilicateVaporMass - trialAtmosphere.atmosphericSilicateVaporMassKilograms;
                const double actualVaporized = std::min(vaporizeRequest, 0.50 * surface.totalBasaltMassKilograms);
                trialAtmosphere.atmosphericSilicateVaporMassKilograms += actualVaporized;
                signedBasaltMassDeltaKilograms = -actualVaporized;
            }
        }

        const double trialTargetVolatileEnergy =
            computeVolatileReservoirTargetEnergyJoules(trialAtmosphere, clampedCandidate, meanMantleTemperature) +
            clampedPendingCarbonDioxide * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin * clampedCandidate;
        const double requiredCrustEnergyChange = crustHeatCapacity * (clampedCandidate - initialSurfaceTemperature) +
                                                 signedBasaltMassDeltaKilograms * referenceCrustSpecificEnthalpy;
        return requiredCrustEnergyChange + trialTargetVolatileEnergy - storedVolatileEnergy;
    };

    const double residualAtInitial = evaluateCoupledEnergyResidualJoules(initialSurfaceTemperature);
    if (std::abs(residualAtInitial) <= 1.0e-12 * std::max(storedVolatileEnergy, 1.0)) {
        return initialSurfaceTemperature;
    }

    double lowerTemperature = 10.0;
    double upperTemperature = 6000.0;
    if (residualAtInitial > 0.0) {
        upperTemperature = initialSurfaceTemperature;
        if (evaluateCoupledEnergyResidualJoules(lowerTemperature) >= 0.0) {
            return lowerTemperature;
        }
    } else {
        lowerTemperature = initialSurfaceTemperature;
        if (evaluateCoupledEnergyResidualJoules(upperTemperature) <= 0.0) {
            return upperTemperature;
        }
    }

    for (int iteration = 0; iteration < 44; ++iteration) {
        const double midpointTemperature = 0.5 * (lowerTemperature + upperTemperature);
        const double midpointResidual = evaluateCoupledEnergyResidualJoules(midpointTemperature);
        if (midpointResidual >= 0.0) {
            upperTemperature = midpointTemperature;
        } else {
            lowerTemperature = midpointTemperature;
        }
        if ((upperTemperature - lowerTemperature) < 1.0e-8) {
            break;
        }
    }
    return 0.5 * (lowerTemperature + upperTemperature);
}

// Synchronizes H2O vapor <-> condensed surface water and silicate rock vapor <-> basalt crust to exact Dalton
// Clausius-Clapeyron coexistence at the supplied equilibrium surface temperature.
VaporPhaseEquilibriumDelta equilibrateAtmosphericVaporPhases(planetColumns::PlanetColumns& columns,
                                                             const GlobalColumnSurfaceSummary& surface,
                                                             double equilibriumSurfaceTemperatureKelvin, double gravity,
                                                             core::WorkQueue* workQueue) {
    VaporPhaseEquilibriumDelta delta{};
    auto& atmosphere = columns.atmosphere;
    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double equilibriumTemperature = std::max(equilibriumSurfaceTemperatureKelvin, 10.0);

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
        const double waterSaturation = computeWaterSaturationVaporPressurePascals(equilibriumTemperature);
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
        const double silicateSaturationPressure = computeSilicateSaturationVaporPressurePascals(equilibriumTemperature);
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
                   equilibriumTemperature > 2200.0 && surface.totalBasaltMassKilograms > 0.0) {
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
                                      double targetSurfaceTemperatureKelvin, bool crustBasaltMassChanged,
                                      core::WorkQueue* workQueue,
                                      double pendingAtmosphericCarbonDioxideKilograms = 0.0) {
    auto& atmosphere = columns.atmosphere;
    const double clampedSurfaceTemperature = std::max(targetSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);
    const double targetVolatileEnergy =
        computeVolatileReservoirTargetEnergyJoules(atmosphere, clampedSurfaceTemperature, meanMantleTemperature) +
        std::max(0.0, pendingAtmosphericCarbonDioxideKilograms) * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
            clampedSurfaceTemperature;
    const double rawEnergyIntoCrust = atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetVolatileEnergy;
    const double desiredEnergyIntoCrust =
        rawEnergyIntoCrust > 0.0
            ? std::min(rawEnergyIntoCrust, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12))
            : rawEnergyIntoCrust;
    if (std::abs(desiredEnergyIntoCrust) > 1.0) {
        const double actualEnergyIntoCrust =
            transferGlobalCrustThermalEnergy(columns, desiredEnergyIntoCrust, workQueue);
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

void runCoupledSurfacePhaseClosure(planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
                                   ColumnAtmosphereStepSummary& summary, double gravity, core::WorkQueue* workQueue,
                                   double pendingAtmosphericCarbonDioxideKilograms, int maximumIterations) {
    auto& atmosphere = columns.atmosphere;
    const double clampedPendingCarbonDioxide = std::max(0.0, pendingAtmosphericCarbonDioxideKilograms);
    for (int closureIteration = 0; closureIteration < maximumIterations; ++closureIteration) {
        const double equilibriumTemperature = solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(
            atmosphere, workingSurface, gravity, clampedPendingCarbonDioxide);
        const VaporPhaseEquilibriumDelta phaseDelta =
            equilibrateAtmosphericVaporPhases(columns, workingSurface, equilibriumTemperature, gravity, workQueue);
        summary.condensedWaterMassChangeKilograms += phaseDelta.condensedWaterMassChangeKilograms;
        summary.condensedSilicateRainMassKilograms += phaseDelta.condensedSilicateRainMassKilograms;
        summary.vaporizedSilicateMassKilograms += phaseDelta.vaporizedSilicateMassKilograms;
        const double transferredEnergy =
            closeVolatileEnthalpyWithCrust(columns, workingSurface, equilibriumTemperature,
                                           phaseDelta.crustBasaltMassChanged, workQueue, clampedPendingCarbonDioxide);
        const bool columnsMutated = phaseDelta.crustBasaltMassChanged || std::abs(transferredEnergy) > 0.0;
        if (columnsMutated) {
            workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
        }
        const double phaseMassMoved = std::abs(phaseDelta.condensedWaterMassChangeKilograms) +
                                      phaseDelta.condensedSilicateRainMassKilograms +
                                      phaseDelta.vaporizedSilicateMassKilograms;
        const double committedSurfaceTemperature = std::max(workingSurface.meanSurfaceTemperatureKelvin, 10.0);
        const double committedMantleTemperature = std::max(workingSurface.meanMantleTemperatureKelvin, 10.0);
        const double targetVolatileEnergy =
            computeVolatileReservoirTargetEnergyJoules(atmosphere, committedSurfaceTemperature,
                                                       committedMantleTemperature) +
            clampedPendingCarbonDioxide * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
                committedSurfaceTemperature;
        const double residualEnergy =
            std::abs(atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetVolatileEnergy);
        const bool phaseConverged =
            phaseMassMoved <= 1.0e-12 * std::max(atmosphere.totalPlanetaryVolatileMassKilograms(), 1.0) &&
            std::abs(committedSurfaceTemperature - equilibriumTemperature) <= 1.0e-5;
        if (!columnsMutated ||
            (phaseConverged && std::abs(transferredEnergy) <= 1.0e-10 * std::max(targetVolatileEnergy, 1.0) &&
             residualEnergy <= 1.0e-9 * std::max(targetVolatileEnergy, 1.0))) {
            break;
        }
    }
}

} // namespace

ImpactAtmosphericErosionResult applyImpactAtmosphericErosion(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin, bool deferRadiativeRefresh, double projectileMassKilograms) noexcept {
    return applyImpactAtmosphericErosionKernel(columns, projectileRadiusMeters, impactSpeedMetersPerSecond,
                                               escapeVelocityMetersPerSecond, availableKineticEnergyJoules,
                                               effectiveAtmosphereTemperatureKelvin, deferRadiativeRefresh,
                                               projectileMassKilograms);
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
    GlobalColumnSurfaceSummary workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double surfaceArea = workingSurface.totalSurfaceAreaSquareMeters;
    const double meanSurfaceTemperature = std::max(workingSurface.meanSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperature = std::max(workingSurface.meanMantleTemperatureKelvin, 10.0);

    // 1. Coupled Dalton magma-ocean crystallization exsolution (Elkins-Tanton 2008; Bower et al. 2019 Eq. 2).
    const double currentMagmaOceanFraction =
        computeEquilibratingMagmaOceanFraction(workingSurface.meanSurfaceLiquidFraction, meanMantleTemperature);
    if (currentMagmaOceanFraction < atmosphere.minimumObservedMagmaOceanFraction) {
        atmosphere.minimumObservedMagmaOceanFraction = currentMagmaOceanFraction;
        const double equilibratingMeltMass =
            currentMagmaOceanFraction * std::max(workingSurface.totalMantleMassKilograms, 0.0);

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
    if (volcanicMagmaMassKilograms > 0.0 && workingSurface.totalMantleMassKilograms > 0.0) {
        const double meltFractionOfMantle = volcanicMagmaMassKilograms / workingSurface.totalMantleMassKilograms;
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
    double subductedMantleReturnCarbonDioxide = 0.0;
    if (atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0 &&
        tectonicsSummary.subductedBasaltRecycledKilograms > 0.0 && workingSurface.totalBasaltMassKilograms > 0.0) {
        const double subductedRatio =
            tectonicsSummary.subductedBasaltRecycledKilograms / workingSurface.totalBasaltMassKilograms;
        const double oceanicCarbonateShare =
            std::max(0.05, 1.0 - workingSurface.continentalAreaFraction) * oceanicSubductableCarbonateFraction;
        const double recycledFraction = 1.0 - std::exp(-subductedRatio * oceanicCarbonateShare);
        const double recycledCarbonate = atmosphere.crustCarbonateCarbonDioxideMassKilograms * recycledFraction;
        if (recycledCarbonate > 0.0) {
            const double arcVolcanicReturn = recycledCarbonate * subductionCarbonateArcDecarbonationFraction;
            const double mantleReturn = recycledCarbonate - arcVolcanicReturn;
            atmosphere.crustCarbonateCarbonDioxideMassKilograms -= recycledCarbonate;
            stepCarbonDioxideSupplyKilograms += arcVolcanicReturn;
            atmosphere.mantleCarbonDioxideMassKilograms += mantleReturn;
            subductedMantleReturnCarbonDioxide = mantleReturn;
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

    // 3c. Conservative mantle-volatile enthalpy exchange: route isothermal-at-T_m magma-ocean exsolution, volcanic
    //     degassing, subduction-return heating, and exact mantle-dissolved volatile sensible enthalpy changes directly
    //     to mantle columns regardless of surface melt fraction so neither mantle cooling leaks into thin crust nor
    //     surface/bolide heating leaks into the deep mantle.
    {
        const double totalMantleOutgassedWater =
            summary.magmaOceanDegassedWaterMassKilograms + summary.volcanicOutgassedWaterMassKilograms;
        const double totalMantleOutgassedCarbonDioxide =
            summary.magmaOceanDegassedCarbonDioxideMassKilograms + summary.volcanicOutgassedCarbonDioxideMassKilograms;
        const double totalMantleOutgassedNitrogen =
            summary.magmaOceanDegassedNitrogenMassKilograms + summary.volcanicOutgassedNitrogenMassKilograms;
        const double mantleReactionEnthalpyChangeJoules =
            totalMantleOutgassedWater *
                (computeWaterVaporSpecificEnthalpyJoulesPerKilogram(meanMantleTemperature) -
                 computeMantleDissolvedWaterSpecificEnthalpyJoulesPerKilogram(meanMantleTemperature)) +
            totalMantleOutgassedCarbonDioxide *
                (carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin -
                 mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin) *
                meanMantleTemperature +
            totalMantleOutgassedNitrogen *
                (nitrogenGasSpecificHeatJoulesPerKilogramKelvin -
                 mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin) *
                meanMantleTemperature +
            subductedMantleReturnCarbonDioxide *
                (mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin * meanMantleTemperature -
                 crustalCarbonateSpecificHeatJoulesPerKilogramKelvin * meanSurfaceTemperature);

        double mantleVolatileSensibleIntoMantleJoules = 0.0;
        if (atmosphere.lastEquilibratedMantleTemperatureKelvin > 0.0) {
            const double preReactionMantleWaterMass = atmosphere.mantleWaterMassKilograms + totalMantleOutgassedWater;
            const double preReactionMantleCarbonDioxideMass =
                std::max(0.0, atmosphere.mantleCarbonDioxideMassKilograms + totalMantleOutgassedCarbonDioxide -
                                  subductedMantleReturnCarbonDioxide);
            const double preReactionMantleNitrogenMass =
                atmosphere.mantleNitrogenMassKilograms + totalMantleOutgassedNitrogen;
            const double preReactionMantleVolatileHeatCapacity =
                preReactionMantleWaterMass * waterVaporSpecificHeatJoulesPerKilogramKelvin +
                (preReactionMantleCarbonDioxideMass + preReactionMantleNitrogenMass) *
                    mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin;
            mantleVolatileSensibleIntoMantleJoules =
                preReactionMantleVolatileHeatCapacity *
                (atmosphere.lastEquilibratedMantleTemperatureKelvin - meanMantleTemperature);
        }

        const double postReactionMantleVolatileHeatCapacity =
            atmosphere.mantleWaterMassKilograms * waterVaporSpecificHeatJoulesPerKilogramKelvin +
            (atmosphere.mantleCarbonDioxideMassKilograms + atmosphere.mantleNitrogenMassKilograms) *
                mantleDissolvedVolatileSpecificHeatJoulesPerKilogramKelvin;
        const double effectiveMantleRockHeatCapacity =
            std::max(workingSurface.totalMantleMassKilograms, 0.0) *
            planetColumns::mantleSpecificHeatCapacityAtTemperatureJoulesPerKilogramKelvin(meanMantleTemperature);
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
            const double appliedEnergyIntoMantle = transferGlobalMantleThermalEnergy(
                columns, desiredEnergyIntoMantleJoules, workingSurface.totalSolidAngle,
                workingSurface.totalMantleEnergyJoules, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergyIntoMantle;
            if (std::abs(appliedEnergyIntoMantle) > 0.0) {
                workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
            }
        }
    }

    // 4 & 5. Pre-escape coupled Dalton H2O/silicate phase equilibration so weathering and space escape act on exact
    //        self-consistent gas phases and buffered surface temperature.
    runCoupledSurfacePhaseClosure(columns, workingSurface, summary, gravity, workQueue,
                                  stepCarbonDioxideSupplyKilograms, 4);

    // 6. Coupled carbonate-silicate weathering thermostat & 7. Secular atmospheric escape to space.
    // Neither weathering nor space escape mutates column arrays, so workingSurface remains valid directly into step 8.
    if (applySecularWeatheringAndEscape) {
        summary.weatheredCarbonDioxideMassKilograms = solveCoupledCarbonateSilicateWeathering(
            columns, workingSurface, interval, stepCarbonDioxideSupplyKilograms);
        summary.spaceEscapedMassKilograms = applySecularAtmosphericEscape(columns, workingSurface, interval);
    }

    // 8. Final self-consistent coupled phase + enthalpy closure so committed gas partial pressures, surface
    // temperature,
    //    and stored volatile internal energy match exact Clausius-Clapeyron coexistence without lag or oscillation.
    runCoupledSurfacePhaseClosure(columns, workingSurface, summary, gravity, workQueue, 0.0, 8);

    atmosphere.lastEquilibratedMantleTemperatureKelvin = std::max(workingSurface.meanMantleTemperatureKelvin, 1.0);
    refreshDerivedAtmosphereState(atmosphere, gravity, workingSurface.totalSurfaceAreaSquareMeters,
                                  workingSurface.meanSurfaceTemperatureKelvin, workingSurface.meanBareBondAlbedo);
    return summary;
}

} // namespace derivean::simulation::columnAtmosphere
