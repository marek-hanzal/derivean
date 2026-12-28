// Cohesive localized surface vapor-phase equilibrium & enthalpy closure (463 lines): owns Dalton H2O evaporation and
// condensation latent heat localization, local hot-column silicate rock-vapor equilibrium (Hertz-Knudsen area-weighted
// saturation), and reservoir-partitioned sensible enthalpy closure.
#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/VaporPhaseEquilibriumDelta.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {
namespace {

struct LocalPhaseClosureContext {
    std::vector<double> condensationWeights;
    std::vector<double> evaporationWeights;
    double condensationLatentEnergyScaleJoules = 0.0;
    double evaporationLatentEnergyScaleJoules = 0.0;
    bool hasWaterCondensation = false;
    bool hasWaterEvaporation = false;
    bool hasSilicatePhaseChange = false;
    bool closureHadWaterCondensation = false;
    bool closureHadWaterEvaporation = false;
    std::vector<double> closureCondensationWeights;
    std::vector<double> closureEvaporationWeights;
    double closureCondensationLatentScaleJoules = 0.0;
    double closureEvaporationLatentScaleJoules = 0.0;
};

void buildWaterCondensationWeights(const planetColumns::PlanetColumns& columns, double preWaterPartialPressurePascals,
                                   double equilibriumTemperatureKelvin, std::vector<double>& weightsOut) {
    const std::uint32_t cellCount = columns.columnCount();
    weightsOut.assign(cellCount, 0.0);
    double totalWeight = 0.0;
    const double effectiveSaturationCeilingPascals =
        std::max(preWaterPartialPressurePascals,
                 computeWaterSaturationVaporPressurePascals(std::max(equilibriumTemperatureKelvin, 10.0)));
    if (effectiveSaturationCeilingPascals > 0.0) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
            if (surfaceTemperature >= waterCriticalPointTemperatureKelvin ||
                planetColumns::hasSurfaceAccessiblePercolatingMelt(surfaceTemperature,
                                                                   columns.surfaceLiquidFraction[cellIndex],
                                                                   columns.lithosphereThicknessMeters[cellIndex])) {
                continue;
            }
            const double localSaturation = computeWaterSaturationVaporPressurePascals(surfaceTemperature);
            if (localSaturation < effectiveSaturationCeilingPascals) {
                const double affinity =
                    std::clamp(1.0 - (localSaturation / effectiveSaturationCeilingPascals), 1.0e-6, 1.0);
                const double capacity =
                    computeColumnCrustThermalCapacity(columns, cellIndex).heatCapacityJoulesPerKelvin;
                const double weight = capacity * affinity;
                weightsOut[cellIndex] = weight;
                totalWeight += weight;
            }
        }
    }
    if (!(totalWeight > 0.0)) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
            if (surfaceTemperature < waterCriticalPointTemperatureKelvin &&
                surfaceTemperature <= equilibriumTemperatureKelvin &&
                !planetColumns::hasSurfaceAccessiblePercolatingMelt(surfaceTemperature,
                                                                    columns.surfaceLiquidFraction[cellIndex],
                                                                    columns.lithosphereThicknessMeters[cellIndex])) {
                const double capacity =
                    computeColumnCrustThermalCapacity(columns, cellIndex).heatCapacityJoulesPerKelvin;
                weightsOut[cellIndex] = capacity;
                totalWeight += capacity;
            }
        }
    }
    if (!(totalWeight > 0.0)) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (columns.surfaceTemperatureKelvin[cellIndex] < waterCriticalPointTemperatureKelvin) {
                weightsOut[cellIndex] =
                    computeColumnCrustThermalCapacity(columns, cellIndex).heatCapacityJoulesPerKelvin;
            }
        }
    }
}

VaporPhaseEquilibriumDelta equilibrateAtmosphericVaporPhases(planetColumns::PlanetColumns& columns,
                                                             const GlobalColumnSurfaceSummary& surface,
                                                             double equilibriumSurfaceTemperatureKelvin,
                                                             double gravityMetersPerSecondSquared,
                                                             core::WorkQueue* workQueue,
                                                             LocalPhaseClosureContext& localContext) {
    VaporPhaseEquilibriumDelta delta{};
    auto& atmosphere = columns.atmosphere;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double equilibriumTemperature = std::max(equilibriumSurfaceTemperatureKelvin, 10.0);

    localContext.hasWaterCondensation = false;
    localContext.hasWaterEvaporation = false;
    localContext.hasSilicatePhaseChange = false;
    localContext.condensationLatentEnergyScaleJoules = 0.0;
    localContext.evaporationLatentEnergyScaleJoules = 0.0;
    localContext.condensationWeights.clear();
    localContext.evaporationWeights.clear();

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
        localContext.hasWaterCondensation = true;

        buildWaterCondensationWeights(columns, preWaterPartialPressure, equilibriumTemperature,
                                      localContext.condensationWeights);
        localContext.closureHadWaterCondensation = true;
        localContext.closureCondensationWeights = localContext.condensationWeights;
        const double condensationLatentEnergy =
            delta.condensedWaterMassChangeKilograms *
            computeWaterLatentHeatOfVaporizationJoulesPerKilogram(equilibriumTemperature);
        localContext.condensationLatentEnergyScaleJoules = condensationLatentEnergy;
        localContext.closureCondensationLatentScaleJoules += condensationLatentEnergy;
        const double cappedCondensationEnergy =
            std::min(condensationLatentEnergy, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12));
        if (cappedCondensationEnergy > 1.0) {
            const double appliedEnergy = transferWeightedCrustThermalEnergy(
                columns, cappedCondensationEnergy, localContext.condensationWeights, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergy;
        }
    } else if (waterEquilibrium.condensedWaterMassChangeKilograms < 0.0) {
        const double requestedEvaporation = -waterEquilibrium.condensedWaterMassChangeKilograms;
        const double takenFromBuffer = std::min(initialBufferMass, requestedEvaporation);
        atmosphere.condensedSurfaceWaterMassKilograms = std::max(0.0, initialBufferMass - takenFromBuffer);
        const double remainingSpatialRequest = std::max(0.0, requestedEvaporation - takenFromBuffer);
        std::vector<double> withdrawnPerColumn;
        std::vector<double> lostIcePerColumn;
        const double takenFromSpatial =
            remainingSpatialRequest > 0.0
                ? columnHydrosphere::withdrawSpatialSurfaceWaterMassKilograms(
                      columns, remainingSpatialRequest, workQueue, &withdrawnPerColumn, &lostIcePerColumn)
                : 0.0;
        const double actualEvaporated = takenFromBuffer + takenFromSpatial;
        atmosphere.atmosphericWaterVaporMassKilograms = initialVaporMass + actualEvaporated;
        delta.condensedWaterMassChangeKilograms = -actualEvaporated;
        delta.withdrawnSpatialWaterMassKilograms = takenFromSpatial;
        localContext.hasWaterEvaporation = actualEvaporated > 0.0;

        if (takenFromSpatial > 0.0) {
            std::vector<double> localCoolingJoules(cellCount, 0.0);
            localContext.evaporationWeights.assign(cellCount, 0.0);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double evaporatedMass = withdrawnPerColumn[cellIndex];
                const double lostIceMass = lostIcePerColumn[cellIndex];
                if (evaporatedMass > 0.0 || lostIceMass > 0.0) {
                    const double localLatent = computeWaterLatentHeatOfVaporizationJoulesPerKilogram(
                        std::max(columns.surfaceTemperatureKelvin[cellIndex], 10.0));
                    const double localEnergy =
                        evaporatedMass * localLatent + lostIceMass * waterLatentHeatOfFusionJoulesPerKilogram;
                    localCoolingJoules[cellIndex] = -localEnergy;
                    localContext.evaporationWeights[cellIndex] = localEnergy;
                    localContext.evaporationLatentEnergyScaleJoules += localEnergy;
                }
            }
            const double appliedLocalCooling =
                transferLocalColumnCrustThermalEnergy(columns, localCoolingJoules, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedLocalCooling;
            localContext.closureHadWaterEvaporation = true;
            localContext.closureEvaporationWeights = localContext.evaporationWeights;
            localContext.closureEvaporationLatentScaleJoules += localContext.evaporationLatentEnergyScaleJoules;
        }
        if (takenFromBuffer > 0.0) {
            const double bufferLatentCooling =
                -takenFromBuffer * computeWaterLatentHeatOfVaporizationJoulesPerKilogram(equilibriumTemperature);
            localContext.evaporationLatentEnergyScaleJoules += std::abs(bufferLatentCooling);
            std::vector<double> bufferWeights(cellCount, 0.0);
            double bufferWeightSum = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (columns.waterMassKilograms[cellIndex] > 0.0 || columns.surfaceIceMassKilograms[cellIndex] > 0.0) {
                    const double capacity =
                        computeColumnCrustThermalCapacity(columns, cellIndex).heatCapacityJoulesPerKelvin;
                    bufferWeights[cellIndex] = capacity;
                    bufferWeightSum += capacity;
                }
            }
            const double appliedBufferCooling =
                bufferWeightSum > 0.0
                    ? transferWeightedCrustThermalEnergy(columns, bufferLatentCooling, bufferWeights, workQueue)
                    : transferGlobalCrustThermalEnergy(columns, bufferLatentCooling, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedBufferCooling;
        }
    }

    // 2. Silicate rock-vapor local hot-column Hertz-Knudsen Dalton equilibrium ("fiery rock rain", Stewart et al. 2019;
    //    Zahnle et al. 2007): responds to local hot/molten (>2200 K) columns even when global mean T < 1200 K.
    double areaWeightedSilicateSaturation = 0.0;
    double hotVaporizingBasaltMass = 0.0;
    std::vector<double> hotVaporizeWeights(cellCount, 0.0);
    std::vector<double> hotVaporizeMaximumRemovalKilograms(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
        if (surfaceTemperature >= 1200.0) {
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
            const double localSaturation = computeSilicateSaturationVaporPressurePascals(surfaceTemperature);
            areaWeightedSilicateSaturation += area * localSaturation;
            if (surfaceTemperature > 2200.0 && columns.basaltMassKilograms[cellIndex] > 0.0) {
                const ColumnCrustThermalCapacity capacity = computeColumnCrustThermalCapacity(columns, cellIndex);
                const double availableWithdrawal =
                    computeAvailableColumnCrustWithdrawalJoules(columns, cellIndex, capacity);
                const double specificVaporEnthalpy =
                    computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(surfaceTemperature);
                const double thermallyRemovableBasalt =
                    specificVaporEnthalpy > 0.0 ? (0.85 * availableWithdrawal / specificVaporEnthalpy) : 0.0;
                const double removableBasalt =
                    std::min(maximumSilicateVaporCrustMassFraction * columns.basaltMassKilograms[cellIndex],
                             thermallyRemovableBasalt);
                if (removableBasalt > 0.0) {
                    hotVaporizingBasaltMass += removableBasalt;
                    hotVaporizeWeights[cellIndex] = area * localSaturation;
                    hotVaporizeMaximumRemovalKilograms[cellIndex] = removableBasalt;
                }
            }
        }
    }
    const double effectiveSilicateSaturation = areaWeightedSilicateSaturation / std::max(surfaceArea, 1.0);
    const double currentSilicateVapor = std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms);
    const double desiredSilicateVapor = computeDaltonSaturatedSilicateVaporMassKilograms(
        atmosphere.atmosphericWaterVaporMassKilograms, atmosphere.atmosphericCarbonDioxideMassKilograms,
        atmosphere.atmosphericNitrogenMassKilograms, effectiveSilicateSaturation, surfaceArea,
        gravityMetersPerSecondSquared, atmosphere.atmosphericOxygenMassKilograms);
    const double targetSilicateVapor =
        std::min(desiredSilicateVapor,
                 maximumSilicateVaporCrustMassFraction * (surface.totalBasaltMassKilograms + currentSilicateVapor));

    if (currentSilicateVapor > targetSilicateVapor) {
        const double currentSilicatePartialPressure = computeSpeciesPartialPressurePascals(
            atmosphere, currentSilicateVapor, silicateVaporMolarMassKilogramsPerMole, surfaceArea,
            gravityMetersPerSecondSquared);
        std::vector<double> condensationBasaltWeights(cellCount, 0.0);
        double condensationWeightSum = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double localSaturation =
                computeSilicateSaturationVaporPressurePascals(columns.surfaceTemperatureKelvin[cellIndex]);
            const double deficit = std::max(0.0, currentSilicatePartialPressure - localSaturation);
            if (deficit > 0.0) {
                const double weight = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0) * deficit;
                condensationBasaltWeights[cellIndex] = weight;
                condensationWeightSum += weight;
            }
        }
        if (!(condensationWeightSum > 0.0)) {
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                condensationBasaltWeights[cellIndex] = grid.cellSolidAnglesSteradians[cellIndex];
            }
        }
        std::vector<double> appliedBasaltDelta;
        const double deposited =
            transferWeightedCrustBasaltMass(columns, currentSilicateVapor - targetSilicateVapor,
                                            condensationBasaltWeights, workQueue, &appliedBasaltDelta);
        atmosphere.atmosphericSilicateVaporMassKilograms = std::max(0.0, currentSilicateVapor - deposited);
        delta.condensedSilicateRainMassKilograms = deposited;
        delta.crustBasaltMassChanged = deposited > 0.0;
        localContext.hasSilicatePhaseChange = deposited > 0.0;
        if (deposited > 0.0) {
            std::vector<double> localEnthalpy(cellCount, 0.0);
            double totalDesiredEnthalpy = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (appliedBasaltDelta[cellIndex] > 0.0) {
                    const double energy = appliedBasaltDelta[cellIndex] *
                                          computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(
                                              std::max(columns.surfaceTemperatureKelvin[cellIndex], 10.0));
                    localEnthalpy[cellIndex] = energy;
                    totalDesiredEnthalpy += energy;
                }
            }
            const double availableVolatileEnergy =
                std::max(0.0, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12));
            if (totalDesiredEnthalpy > availableVolatileEnergy && totalDesiredEnthalpy > 0.0) {
                const double scale = availableVolatileEnergy / totalDesiredEnthalpy;
                for (double& energy : localEnthalpy) {
                    energy *= scale;
                }
            }
            const double appliedEnergy = transferLocalColumnCrustThermalEnergy(columns, localEnthalpy, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergy;
        }
    } else if (targetSilicateVapor > currentSilicateVapor && hotVaporizingBasaltMass > 0.0) {
        const double requestedVaporization =
            std::min(targetSilicateVapor - currentSilicateVapor, hotVaporizingBasaltMass);
        std::vector<double> appliedBasaltDelta;
        const double signedDelta =
            transferWeightedCrustBasaltMass(columns, -requestedVaporization, hotVaporizeWeights, workQueue,
                                            &appliedBasaltDelta, hotVaporizeMaximumRemovalKilograms);
        const double actualVaporized = std::max(0.0, -signedDelta);
        atmosphere.atmosphericSilicateVaporMassKilograms += actualVaporized;
        delta.vaporizedSilicateMassKilograms = actualVaporized;
        delta.crustBasaltMassChanged = actualVaporized > 0.0;
        localContext.hasSilicatePhaseChange = actualVaporized > 0.0;
        if (actualVaporized > 0.0) {
            std::vector<double> localEnthalpy(cellCount, 0.0);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (appliedBasaltDelta[cellIndex] < 0.0) {
                    localEnthalpy[cellIndex] = appliedBasaltDelta[cellIndex] *
                                               computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(
                                                   std::max(columns.surfaceTemperatureKelvin[cellIndex], 10.0));
                }
            }
            const double appliedEnergy = transferLocalColumnCrustThermalEnergy(columns, localEnthalpy, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergy;
        }
    }
    return delta;
}

double closeVolatileEnthalpyWithCrust(planetColumns::PlanetColumns& columns, const GlobalColumnSurfaceSummary& surface,
                                      double targetSurfaceTemperatureKelvin, bool crustBasaltMassChanged,
                                      const LocalPhaseClosureContext& localContext, core::WorkQueue* workQueue,
                                      double pendingAtmosphericCarbonDioxideKilograms = 0.0) {
    auto& atmosphere = columns.atmosphere;
    const std::uint32_t cellCount = columns.columnCount();
    const double clampedSurfaceTemperature = std::max(targetSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);
    const double targetVolatileEnergy = computeTargetVolatileWithPendingCarbonDioxideJoules(
        atmosphere, clampedSurfaceTemperature, meanMantleTemperature, surface.totalSpatialSurfaceWaterMassKilograms,
        surface.totalSpatialSurfaceIceMassKilograms, pendingAtmosphericCarbonDioxideKilograms,
        surface.totalSpatialVegetationCarbonMassKilograms, surface.totalCrustalPoreFluidMassKilograms);
    const double rawEnergyIntoCrust = atmosphere.volatileAndAtmosphereInternalEnergyJoules - targetVolatileEnergy;
    const double desiredEnergyIntoCrust =
        rawEnergyIntoCrust > 0.0
            ? std::min(rawEnergyIntoCrust, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12))
            : rawEnergyIntoCrust;

    double totalAppliedEnergy = 0.0;
    if (std::abs(desiredEnergyIntoCrust) > 1.0) {
        // Phase-change latent heat was already exchanged strictly locally inside equilibrateAtmosphericVaporPhases.
        // Route residual sensible enthalpy closure to the participating condensing/evaporating columns whenever it is
        // driven by an active phase change (keeping dry non-participating columns strictly untouched), and use global
        // crust equilibration (consistent with SolveCoupledSurfacePhaseTemperature) for general 0D thermal/radiative
        // sensible-heat adjustments so thin oceanic crust is never overloaded by planet-wide sensible enthalpy swings.
        double appliedEnergy = 0.0;
        const bool useCurrentCondensationWeights =
            localContext.hasWaterCondensation && localContext.condensationWeights.size() == cellCount &&
            std::abs(desiredEnergyIntoCrust) <= 2.0 * localContext.condensationLatentEnergyScaleJoules;
        const bool useCurrentEvaporationWeights =
            localContext.hasWaterEvaporation && localContext.evaporationWeights.size() == cellCount &&
            std::abs(desiredEnergyIntoCrust) <= 2.0 * localContext.evaporationLatentEnergyScaleJoules;
        const bool useClosureCondensationWeights =
            localContext.closureHadWaterCondensation && localContext.closureCondensationWeights.size() == cellCount &&
            std::abs(desiredEnergyIntoCrust) <= 2.0 * localContext.closureCondensationLatentScaleJoules;
        const bool useClosureEvaporationWeights =
            localContext.closureHadWaterEvaporation && localContext.closureEvaporationWeights.size() == cellCount &&
            std::abs(desiredEnergyIntoCrust) <= 2.0 * localContext.closureEvaporationLatentScaleJoules;
        if (useCurrentCondensationWeights) {
            appliedEnergy = transferWeightedCrustThermalEnergy(columns, desiredEnergyIntoCrust,
                                                               localContext.condensationWeights, workQueue);
        } else if (useCurrentEvaporationWeights) {
            appliedEnergy = transferWeightedCrustThermalEnergy(columns, desiredEnergyIntoCrust,
                                                               localContext.evaporationWeights, workQueue);
        } else if (useClosureCondensationWeights) {
            appliedEnergy = transferWeightedCrustThermalEnergy(columns, desiredEnergyIntoCrust,
                                                               localContext.closureCondensationWeights, workQueue);
        } else if (useClosureEvaporationWeights) {
            appliedEnergy = transferWeightedCrustThermalEnergy(columns, desiredEnergyIntoCrust,
                                                               localContext.closureEvaporationWeights, workQueue);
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
    LocalPhaseClosureContext localContext{};
    for (int closureIteration = 0; closureIteration < maximumIterations; ++closureIteration) {
        const double equilibriumTemperature = solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(
            columns, atmosphere, workingSurface, gravityMetersPerSecondSquared, clampedPendingCarbonDioxide);
        const VaporPhaseEquilibriumDelta phaseDelta = equilibrateAtmosphericVaporPhases(
            columns, workingSurface, equilibriumTemperature, gravityMetersPerSecondSquared, workQueue, localContext);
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
                                                                        phaseDelta.crustBasaltMassChanged, localContext,
                                                                        workQueue, clampedPendingCarbonDioxide);
        const bool columnsMutated =
            phaseDelta.crustBasaltMassChanged || phaseDelta.withdrawnSpatialWaterMassKilograms > 0.0 ||
            std::abs(phaseDelta.condensedWaterMassChangeKilograms) > 0.0 || std::abs(transferredEnergy) > 0.0;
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
            clampedPendingCarbonDioxide, workingSurface.totalSpatialVegetationCarbonMassKilograms,
            workingSurface.totalCrustalPoreFluidMassKilograms);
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
