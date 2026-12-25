#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/VaporPhaseEquilibriumDelta.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAtmosphere::detail {
namespace {

// Synchronizes H2O vapor <-> condensed surface water and silicate rock vapor <-> basalt crust to exact Dalton
// Clausius-Clapeyron coexistence at the supplied equilibrium surface temperature.
VaporPhaseEquilibriumDelta equilibrateAtmosphericVaporPhases(planetColumns::PlanetColumns& columns,
                                                             const GlobalColumnSurfaceSummary& surface,
                                                             double equilibriumSurfaceTemperatureKelvin,
                                                             double gravityMetersPerSecondSquared,
                                                             core::WorkQueue* workQueue) {
    VaporPhaseEquilibriumDelta delta{};
    auto& atmosphere = columns.atmosphere;
    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double equilibriumTemperature = std::max(equilibriumSurfaceTemperatureKelvin, 10.0);

    // 1. H2O vapor <-> condensed surface water exact Dalton phase equilibrium (Wagner & Pruss 2002 / Murphy & Koop).
    const GasColumnInventory dryGasInventory = computeDryGasColumnInventory(
        atmosphere.atmosphericCarbonDioxideMassKilograms, atmosphere.atmosphericNitrogenMassKilograms,
        atmosphere.atmosphericSilicateVaporMassKilograms, atmosphere.atmosphericOxygenMassKilograms);
    const double waterSaturation = computeWaterSaturationVaporPressurePascals(equilibriumTemperature);
    const double initialVaporMass = std::max(0.0, atmosphere.atmosphericWaterVaporMassKilograms);
    const double initialBufferMass = std::max(0.0, atmosphere.condensedSurfaceWaterMassKilograms);
    const double initialSpatialMass = std::max(0.0, surface.totalSpatialSurfaceWaterMassKilograms);
    const WaterVaporEquilibriumResult waterEquilibrium =
        equilibrateDaltonWaterVaporPhase(initialVaporMass, initialBufferMass + initialSpatialMass, dryGasInventory,
                                         waterSaturation, surfaceArea, gravityMetersPerSecondSquared);
    if (waterEquilibrium.condensedWaterMassChangeKilograms >= 0.0) {
        atmosphere.atmosphericWaterVaporMassKilograms = waterEquilibrium.atmosphericWaterVaporMassKilograms;
        atmosphere.condensedSurfaceWaterMassKilograms =
            initialBufferMass + waterEquilibrium.condensedWaterMassChangeKilograms;
        delta.condensedWaterMassChangeKilograms = waterEquilibrium.condensedWaterMassChangeKilograms;
    } else {
        const double requestedEvaporation = -waterEquilibrium.condensedWaterMassChangeKilograms;
        const double takenFromBuffer = std::min(initialBufferMass, requestedEvaporation);
        atmosphere.condensedSurfaceWaterMassKilograms = std::max(0.0, initialBufferMass - takenFromBuffer);
        const double remainingSpatialRequest = std::max(0.0, requestedEvaporation - takenFromBuffer);
        const double takenFromSpatial = remainingSpatialRequest > 0.0
                                            ? columnHydrosphere::withdrawSpatialSurfaceWaterMassKilograms(
                                                  columns, remainingSpatialRequest, workQueue)
                                            : 0.0;
        const double actualEvaporated = takenFromBuffer + takenFromSpatial;
        atmosphere.atmosphericWaterVaporMassKilograms = initialVaporMass + actualEvaporated;
        delta.condensedWaterMassChangeKilograms = -actualEvaporated;
        delta.withdrawnSpatialWaterMassKilograms = takenFromSpatial;
    }

    // 2. Silicate rock-vapor exact Dalton equilibrium ("fiery rock rain", Stewart et al. 2019; Zahnle et al. 2007).
    const SilicateVaporEquilibriumResult silicateEquilibrium = computeDaltonSilicateVaporEquilibrium(
        atmosphere.atmosphericSilicateVaporMassKilograms, surface.totalBasaltMassKilograms,
        atmosphere.atmosphericWaterVaporMassKilograms, atmosphere.atmosphericCarbonDioxideMassKilograms,
        atmosphere.atmosphericNitrogenMassKilograms, equilibriumTemperature, surfaceArea, gravityMetersPerSecondSquared,
        atmosphere.atmosphericOxygenMassKilograms);
    if (silicateEquilibrium.requestedCrustBasaltMassDeltaKilograms > 0.0) {
        const double deposited =
            transferGlobalCrustBasaltMass(columns, silicateEquilibrium.requestedCrustBasaltMassDeltaKilograms,
                                          surface.totalSolidAngle, surface.totalBasaltMassKilograms, workQueue);
        atmosphere.atmosphericSilicateVaporMassKilograms =
            std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms - deposited);
        delta.condensedSilicateRainMassKilograms = deposited;
        delta.crustBasaltMassChanged = deposited > 0.0;
    } else if (silicateEquilibrium.requestedCrustBasaltMassDeltaKilograms < 0.0) {
        const double signedDelta =
            transferGlobalCrustBasaltMass(columns, silicateEquilibrium.requestedCrustBasaltMassDeltaKilograms,
                                          surface.totalSolidAngle, surface.totalBasaltMassKilograms, workQueue);
        const double actualVaporized = std::max(0.0, -signedDelta);
        atmosphere.atmosphericSilicateVaporMassKilograms += actualVaporized;
        delta.vaporizedSilicateMassKilograms = actualVaporized;
        delta.crustBasaltMassChanged = actualVaporized > 0.0;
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
    const double targetVolatileEnergy = computeTargetVolatileWithPendingCarbonDioxideJoules(
        atmosphere, clampedSurfaceTemperature, meanMantleTemperature, surface.totalSpatialSurfaceWaterMassKilograms,
        surface.totalSpatialSurfaceIceMassKilograms, pendingAtmosphericCarbonDioxideKilograms,
        surface.totalSpatialVegetationCarbonMassKilograms);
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
        const std::uint32_t cellCount = columns.columnCount();
        const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    refreshColumnCrustTemperatureAfterEnergyTransfer(columns, columnIndex,
                                                                     columns.crustTemperatureKelvin[columnIndex]);
                }
            });
    }
    return 0.0;
}

} // namespace

void runCoupledSurfacePhaseClosure(planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
                                   ColumnAtmosphereStepSummary& summary, double gravityMetersPerSecondSquared,
                                   core::WorkQueue* workQueue, double pendingAtmosphericCarbonDioxideKilograms,
                                   int maximumIterations) {
    auto& atmosphere = columns.atmosphere;
    const double clampedPendingCarbonDioxide = std::max(0.0, pendingAtmosphericCarbonDioxideKilograms);
    for (int closureIteration = 0; closureIteration < maximumIterations; ++closureIteration) {
        const double equilibriumTemperature = solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(
            atmosphere, workingSurface, gravityMetersPerSecondSquared, clampedPendingCarbonDioxide);
        const VaporPhaseEquilibriumDelta phaseDelta = equilibrateAtmosphericVaporPhases(
            columns, workingSurface, equilibriumTemperature, gravityMetersPerSecondSquared, workQueue);
        summary.condensedWaterMassChangeKilograms += phaseDelta.condensedWaterMassChangeKilograms;
        summary.condensedSilicateRainMassKilograms += phaseDelta.condensedSilicateRainMassKilograms;
        summary.vaporizedSilicateMassKilograms += phaseDelta.vaporizedSilicateMassKilograms;
        if (phaseDelta.withdrawnSpatialWaterMassKilograms > 0.0) {
            workingSurface.totalSpatialSurfaceWaterMassKilograms =
                std::max(0.0, workingSurface.totalSpatialSurfaceWaterMassKilograms -
                                  phaseDelta.withdrawnSpatialWaterMassKilograms);
            workingSurface.totalSpatialSurfaceIceMassKilograms =
                columnHydrosphere::sumSpatialSurfaceIceMassKilograms(columns, workQueue);
        }
        const double transferredEnergy =
            closeVolatileEnthalpyWithCrust(columns, workingSurface, equilibriumTemperature,
                                           phaseDelta.crustBasaltMassChanged, workQueue, clampedPendingCarbonDioxide);
        const bool columnsMutated = phaseDelta.crustBasaltMassChanged ||
                                    phaseDelta.withdrawnSpatialWaterMassKilograms > 0.0 ||
                                    std::abs(transferredEnergy) > 0.0;
        if (columnsMutated) {
            workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
        }
        const double phaseMassMoved = std::abs(phaseDelta.condensedWaterMassChangeKilograms) +
                                      phaseDelta.condensedSilicateRainMassKilograms +
                                      phaseDelta.vaporizedSilicateMassKilograms;
        const double committedSurfaceTemperature = std::max(workingSurface.meanSurfaceTemperatureKelvin, 10.0);
        const double committedMantleTemperature = std::max(workingSurface.meanMantleTemperatureKelvin, 10.0);
        const double targetVolatileEnergy = computeTargetVolatileWithPendingCarbonDioxideJoules(
            atmosphere, committedSurfaceTemperature, committedMantleTemperature,
            workingSurface.totalSpatialSurfaceWaterMassKilograms, workingSurface.totalSpatialSurfaceIceMassKilograms,
            clampedPendingCarbonDioxide, workingSurface.totalSpatialVegetationCarbonMassKilograms);
        const double residualEnergy =
            std::abs(atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetVolatileEnergy);
        const double totalVolatileScale =
            atmosphere.totalPlanetaryVolatileMassKilograms() + workingSurface.totalSpatialSurfaceWaterMassKilograms;
        const bool phaseConverged = phaseMassMoved <= 1.0e-12 * std::max(totalVolatileScale, 1.0) &&
                                    std::abs(committedSurfaceTemperature - equilibriumTemperature) <= 1.0e-5;
        if (!columnsMutated ||
            (phaseConverged && std::abs(transferredEnergy) <= 1.0e-10 * std::max(targetVolatileEnergy, 1.0) &&
             residualEnergy <= 1.0e-9 * std::max(targetVolatileEnergy, 1.0))) {
            break;
        }
    }
}

} // namespace derivean::simulation::columnAtmosphere::detail
