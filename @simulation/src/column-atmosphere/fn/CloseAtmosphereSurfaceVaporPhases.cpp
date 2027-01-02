// Cohesive coupled atmosphere-surface vapor-phase equilibrium closure (303 lines): iterates H2O/silicate Dalton phase
// equilibration, weighted crust latent enthalpy exchange, and targeted surface thermal/basalt refresh.
#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/BuildWaterCondensationWeights.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/fn/EquilibrateSilicateVaporPhase.hpp"
#include "column-atmosphere/fn/RefreshSurfacePhaseClosureSummary.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/VaporPhaseEquilibriumDelta.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {
namespace {

VaporPhaseEquilibriumDelta equilibrateAtmosphericVaporPhases(planetColumns::PlanetColumns& columns,
                                                             const GlobalColumnSurfaceSummary& surface,
                                                             double equilibriumSurfaceTemperatureKelvin,
                                                             double gravityMetersPerSecondSquared,
                                                             core::WorkQueue* workQueue,
                                                             AtmospherePhaseClosureWorkspace& workspace) {
    VaporPhaseEquilibriumDelta delta{};
    auto& atmosphere = columns.atmosphere;
    const std::uint32_t cellCount = columns.columnCount();
    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double equilibriumTemperature = std::max(equilibriumSurfaceTemperatureKelvin, 10.0);
    workspace.resetForIteration();

    // 1. H2O vapor <-> condensed surface water exact Dalton phase equilibrium with localized latent heat exchange.
    const double preWaterPartialPressure = computeSpeciesPartialPressurePascals(
        atmosphere, atmosphere.atmosphericWaterVaporMassKilograms, waterMolarMassKilogramsPerMole, surfaceArea,
        gravityMetersPerSecondSquared);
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
    if (waterEquilibrium.condensedWaterMassChangeKilograms > 0.0) {
        atmosphere.atmosphericWaterVaporMassKilograms = waterEquilibrium.atmosphericWaterVaporMassKilograms;
        atmosphere.condensedSurfaceWaterMassKilograms =
            initialBufferMass + waterEquilibrium.condensedWaterMassChangeKilograms;
        delta.condensedWaterMassChangeKilograms = waterEquilibrium.condensedWaterMassChangeKilograms;
        workspace.hasWaterCondensation = true;

        buildWaterCondensationWeights(columns, preWaterPartialPressure, equilibriumTemperature,
                                      workspace.condensationWeights);
        workspace.closureHadWaterCondensation = true;
        workspace.closureCondensationWeights.assign(workspace.condensationWeights.begin(),
                                                    workspace.condensationWeights.end());
        const double condensationLatentEnergy =
            delta.condensedWaterMassChangeKilograms *
            computeWaterLatentHeatOfVaporizationJoulesPerKilogram(equilibriumTemperature);
        workspace.condensationLatentEnergyScaleJoules = condensationLatentEnergy;
        workspace.closureCondensationLatentScaleJoules += condensationLatentEnergy;
        const double cappedCondensationEnergy =
            std::min(condensationLatentEnergy, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12));
        if (cappedCondensationEnergy > 1.0) {
            const double appliedEnergy = transferWeightedCrustThermalEnergy(columns, cappedCondensationEnergy,
                                                                            workspace.condensationWeights, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergy;
        }
    } else if (waterEquilibrium.condensedWaterMassChangeKilograms < 0.0) {
        const double requestedEvaporation = -waterEquilibrium.condensedWaterMassChangeKilograms;
        const double takenFromBuffer = std::min(initialBufferMass, requestedEvaporation);
        atmosphere.condensedSurfaceWaterMassKilograms = std::max(0.0, initialBufferMass - takenFromBuffer);
        const double remainingSpatialRequest = std::max(0.0, requestedEvaporation - takenFromBuffer);
        workspace.withdrawnPerColumn.clear();
        workspace.lostIcePerColumn.clear();
        const double takenFromSpatial = remainingSpatialRequest > 0.0
                                            ? columnHydrosphere::withdrawSpatialSurfaceWaterMassKilograms(
                                                  columns, remainingSpatialRequest, workQueue,
                                                  &workspace.withdrawnPerColumn, &workspace.lostIcePerColumn)
                                            : 0.0;
        const double actualEvaporated = takenFromBuffer + takenFromSpatial;
        atmosphere.atmosphericWaterVaporMassKilograms = initialVaporMass + actualEvaporated;
        delta.condensedWaterMassChangeKilograms = -actualEvaporated;
        delta.withdrawnSpatialWaterMassKilograms = takenFromSpatial;
        workspace.hasWaterEvaporation = actualEvaporated > 0.0;

        if (takenFromSpatial > 0.0) {
            workspace.localCoolingJoules.assign(cellCount, 0.0);
            workspace.evaporationWeights.assign(cellCount, 0.0);
            const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
            const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
            planetColumns::DeterministicChunkBuffer<double> chunkLatentScale(chunkCount, 0.0);
            double* chunkLatentScaleData = chunkLatentScale.data();
            const double* withdrawnData = workspace.withdrawnPerColumn.data();
            const double* lostIceData = workspace.lostIcePerColumn.data();
            double* localCoolingData = workspace.localCoolingJoules.data();
            double* evaporationWeightsData = workspace.evaporationWeights.data();
            core::WorkQueue* activeQueue = (cellCount >= 4096U) ? workQueue : nullptr;
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, activeQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localScaleSum{};
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double evaporatedMass = withdrawnData[cellIndex];
                        const double lostIceMass = lostIceData[cellIndex];
                        if (evaporatedMass > 0.0 || lostIceMass > 0.0) {
                            const double localLatent = computeWaterLatentHeatOfVaporizationJoulesPerKilogram(
                                std::max(columns.surfaceTemperatureKelvin[cellIndex], 10.0));
                            const double localEnergy =
                                evaporatedMass * localLatent + lostIceMass * waterLatentHeatOfFusionJoulesPerKilogram;
                            localCoolingData[cellIndex] = -localEnergy;
                            evaporationWeightsData[cellIndex] = localEnergy;
                            world::accumulate(localScaleSum, localEnergy);
                        }
                    }
                    chunkLatentScaleData[chunkIndex] = world::combined(localScaleSum);
                });
            workspace.evaporationLatentEnergyScaleJoules +=
                planetColumns::sumDeterministicChunkTotals(chunkLatentScale.span());
            const double appliedLocalCooling =
                transferLocalColumnCrustThermalEnergy(columns, workspace.localCoolingJoules, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedLocalCooling;
            workspace.closureHadWaterEvaporation = true;
            workspace.closureEvaporationWeights.assign(workspace.evaporationWeights.begin(),
                                                       workspace.evaporationWeights.end());
            workspace.closureEvaporationLatentScaleJoules += workspace.evaporationLatentEnergyScaleJoules;
        }
        if (takenFromBuffer > 0.0) {
            workspace.evaporationLatentEnergyScaleJoules += applyCondensedBufferEvaporationCooling(
                columns, takenFromBuffer, equilibriumTemperature, workspace.bufferWeights, workQueue);
        }
    }

    equilibrateSilicateVaporPhase(columns, surface, gravityMetersPerSecondSquared, workQueue, workspace, delta);
    return delta;
}

double closeVolatileEnthalpyWithCrust(planetColumns::PlanetColumns& columns, const GlobalColumnSurfaceSummary& surface,
                                      double targetSurfaceTemperatureKelvin, bool crustBasaltMassChanged,
                                      const AtmospherePhaseClosureWorkspace& workspace, core::WorkQueue* workQueue,
                                      double pendingAtmosphericCarbonDioxideKilograms = 0.0) {
    auto& atmosphere = columns.atmosphere;
    const std::uint32_t cellCount = columns.columnCount();
    const double clampedSurfaceTemperature = std::max(targetSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);
    const double targetVolatileEnergy = computeTargetVolatileWithPendingCarbonDioxideJoules(
        atmosphere, clampedSurfaceTemperature, meanMantleTemperature, surface.totalSpatialSurfaceWaterMassKilograms,
        surface.totalSpatialSurfaceIceMassKilograms, pendingAtmosphericCarbonDioxideKilograms,
        surface.totalSpatialVegetationCarbonMassKilograms, surface.totalCrustalPoreFluidMassKilograms,
        surface.totalSpatialEvaporiteMassKilograms, surface.totalCrustalPoreCarbonateSoluteMassKilograms,
        surface.totalCrustalPoreSilicaSoluteMassKilograms, surface.totalCrustalPoreHaliteSoluteMassKilograms);
    const double rawEnergyIntoCrust = atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetVolatileEnergy;
    const double desiredEnergyIntoCrust =
        rawEnergyIntoCrust > 0.0
            ? std::min(rawEnergyIntoCrust, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12))
            : rawEnergyIntoCrust;

    double totalAppliedEnergy = 0.0;
    if (std::abs(desiredEnergyIntoCrust) > 1.0) {
        double appliedEnergy = 0.0;
        const auto tryApplyWeighted = [&](bool active, const std::vector<double>& weights, double scale) {
            if (active && weights.size() == cellCount && std::abs(desiredEnergyIntoCrust) <= 2.0 * scale) {
                appliedEnergy = transferWeightedCrustThermalEnergy(columns, desiredEnergyIntoCrust, weights, workQueue);
                return true;
            }
            return false;
        };
        if (!tryApplyWeighted(workspace.hasWaterCondensation, workspace.condensationWeights,
                              workspace.condensationLatentEnergyScaleJoules) &&
            !tryApplyWeighted(workspace.hasWaterEvaporation, workspace.evaporationWeights,
                              workspace.evaporationLatentEnergyScaleJoules) &&
            !tryApplyWeighted(workspace.closureHadWaterCondensation, workspace.closureCondensationWeights,
                              workspace.closureCondensationLatentScaleJoules)) {
            static_cast<void>(tryApplyWeighted(workspace.closureHadWaterEvaporation,
                                               workspace.closureEvaporationWeights,
                                               workspace.closureEvaporationLatentScaleJoules));
        }
        if (std::abs(appliedEnergy) <= 1.0e-12 * std::abs(desiredEnergyIntoCrust)) {
            appliedEnergy = transferGlobalCrustThermalEnergy(columns, desiredEnergyIntoCrust, workQueue);
        }
        atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergy;
        totalAppliedEnergy = appliedEnergy;
    }
    if (crustBasaltMassChanged) {
        const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    refreshColumnCrustTemperatureAfterEnergyTransfer(columns, columnIndex,
                                                                     columns.crustTemperatureKelvin[columnIndex]);
                }
            });
    }
    return totalAppliedEnergy;
}

} // namespace

void runCoupledSurfacePhaseClosure(planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
                                   ColumnAtmosphereStepSummary& summary, double gravityMetersPerSecondSquared,
                                   core::WorkQueue* workQueue, double pendingAtmosphericCarbonDioxideKilograms,
                                   int maximumIterations) {
    auto& atmosphere = columns.atmosphere;
    const double clampedPendingCarbonDioxide = std::max(0.0, pendingAtmosphericCarbonDioxideKilograms);
    AtmospherePhaseClosureWorkspace& workspace = acquireThreadLocalAtmospherePhaseClosureWorkspace();
    scratchMemory::ScopedPooledWorkspace<AtmospherePhaseClosureWorkspace> pooledWorkspace(workspace,
                                                                                          columns.columnCount());
    workspace.resetForRun();
    bool deferredAlbedoRefreshNeeded = false;
    double lastMinimumSurfaceTemperatureKelvin = workingSurface.meanSurfaceTemperatureKelvin;
    for (int closureIteration = 0; closureIteration < maximumIterations; ++closureIteration) {
        const double equilibriumTemperature = solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(
            columns, atmosphere, workingSurface, gravityMetersPerSecondSquared, clampedPendingCarbonDioxide, &workspace,
            workQueue);
        const VaporPhaseEquilibriumDelta phaseDelta = equilibrateAtmosphericVaporPhases(
            columns, workingSurface, equilibriumTemperature, gravityMetersPerSecondSquared, workQueue, workspace);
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
        const double transferredEnergy = closeVolatileEnthalpyWithCrust(columns, workingSurface, equilibriumTemperature,
                                                                        phaseDelta.crustBasaltMassChanged, workspace,
                                                                        workQueue, clampedPendingCarbonDioxide);
        const bool waterChanged = phaseDelta.withdrawnSpatialWaterMassKilograms > 0.0 ||
                                  std::abs(phaseDelta.condensedWaterMassChangeKilograms) > 0.0;
        const bool phaseOrWaterChanged = phaseDelta.crustBasaltMassChanged || waterChanged;
        const bool columnsMutated = phaseOrWaterChanged || std::abs(transferredEnergy) > 0.0;
        if (phaseOrWaterChanged) {
            if (phaseDelta.crustBasaltMassChanged && workingSurface.totalCrustalPoreFluidMassKilograms > 0.0) {
                workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
            } else {
                refreshSurfacePhaseClosureSummary(columns, phaseDelta.crustBasaltMassChanged, waterChanged, workQueue,
                                                  workingSurface, lastMinimumSurfaceTemperatureKelvin);
                deferredAlbedoRefreshNeeded = true;
            }
        } else if (std::abs(transferredEnergy) > 0.0) {
            workingSurface.totalCrustEnergyJoules += transferredEnergy;
            const double approximateTemperatureShift =
                workingSurface.totalCrustHeatCapacityJoulesPerKelvin > 0.0
                    ? (transferredEnergy / workingSurface.totalCrustHeatCapacityJoulesPerKelvin)
                    : 1.0;
            if (std::abs(approximateTemperatureShift) <= 1.0e-6) {
                workingSurface.meanSurfaceTemperatureKelvin =
                    std::max(10.0, workingSurface.meanSurfaceTemperatureKelvin + approximateTemperatureShift);
                workingSurface.meanCrustTemperatureKelvin =
                    std::max(10.0, workingSurface.meanCrustTemperatureKelvin + approximateTemperatureShift);
            } else {
                refreshSurfacePhaseClosureSummary(columns, false, false, workQueue, workingSurface,
                                                  lastMinimumSurfaceTemperatureKelvin);
            }
        }
        const double phaseMassMoved = std::abs(phaseDelta.condensedWaterMassChangeKilograms) +
                                      phaseDelta.condensedSilicateRainMassKilograms +
                                      phaseDelta.vaporizedSilicateMassKilograms;
        const double committedSurfaceTemperature = std::max(workingSurface.meanSurfaceTemperatureKelvin, 10.0);
        const double committedMantleTemperature = std::max(workingSurface.meanMantleTemperatureKelvin, 10.0);
        const double targetVolatileEnergy = computeTargetVolatileWithPendingCarbonDioxideJoules(
            atmosphere, committedSurfaceTemperature, committedMantleTemperature,
            workingSurface.totalSpatialSurfaceWaterMassKilograms, workingSurface.totalSpatialSurfaceIceMassKilograms,
            clampedPendingCarbonDioxide, workingSurface.totalSpatialVegetationCarbonMassKilograms,
            workingSurface.totalCrustalPoreFluidMassKilograms, workingSurface.totalSpatialEvaporiteMassKilograms,
            workingSurface.totalCrustalPoreCarbonateSoluteMassKilograms,
            workingSurface.totalCrustalPoreSilicaSoluteMassKilograms,
            workingSurface.totalCrustalPoreHaliteSoluteMassKilograms);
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
    if (deferredAlbedoRefreshNeeded) {
        const bool pureHotBasaltMagmaOcean =
            workingSurface.meanSurfaceTemperatureKelvin > 380.0 && lastMinimumSurfaceTemperatureKelvin > 300.0 &&
            workingSurface.totalSpatialSurfaceWaterMassKilograms == 0.0 &&
            atmosphere.condensedSurfaceWaterMassKilograms == 0.0 && workingSurface.continentalAreaFraction == 0.0;
        if (!pureHotBasaltMagmaOcean) {
            workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
        }
    }
}

} // namespace derivean::simulation::columnAtmosphere::detail
