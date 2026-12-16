// Cohesive material-agnostic L_surface fluid transport orchestrator (~315 lines): applies basal return and volatile
// condensation, groups simultaneous sources by fluid species, solves coupled spreading, and commits stratigraphy/flux.
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;
constexpr double surfaceCapBurialTransferThresholdMeters = 2000.0;
constexpr double maximumConductiveCoolingSkinThicknessMeters = 5.0;
constexpr double referenceSolidThermalCapacityJoulesPerCubicMeterKelvin = 3.3e6;

[[nodiscard]] std::uint32_t resolveBurialTargetLayerIndex(const SpeciesPropertyLookup& lookup,
                                                          std::uint8_t primarySpeciesKey) noexcept {
    if (primarySpeciesKey < maximumIndexedSpeciesKey && lookup.equations[primarySpeciesKey] != nullptr) {
        const auto& equation = *lookup.equations[primarySpeciesKey];
        const bool isBuoyantEndmember =
            equation.referenceDensityKilogramsPerCubicMeter < lookup.defaultMantleDensityKilogramsPerCubicMeter &&
            equation.partialMeltProductComponent == 0U && equation.metamorphicProductComponent == 0U;
        if (isBuoyantEndmember) {
            return upperCrustLayerIndex;
        }
    }
    return lowerCrustLayerIndex;
}

void decayResidualSurfaceFluidHeatFlux(std::uint32_t cellCount, double stepDurationSeconds,
                                       CrustalSurfaceState& stateInOut) noexcept {
    if (!(stepDurationSeconds > 0.0)) {
        return;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double priorFlux =
            std::max(static_cast<double>(stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]), 0.0);
        if (!(priorFlux > 0.0)) {
            stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] = 0.0F;
            continue;
        }
        const double ambientSkin =
            std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
        const double effectiveSkinThickness =
            std::clamp(static_cast<double>(stateInOut.emplacedSurfaceFluidThicknessMeters[cellIndex]), 0.05,
                       maximumConductiveCoolingSkinThicknessMeters);
        const double linearizedRadiation = 4.0 * 0.92 * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                           ambientSkin * ambientSkin * ambientSkin;
        const double coolingTimescaleSeconds =
            (referenceSolidThermalCapacityJoulesPerCubicMeterKelvin * effectiveSkinThickness) /
            std::max(linearizedRadiation, 1.0e-6);
        const double retainedFlux =
            priorFlux * std::exp(-std::min(stepDurationSeconds / coolingTimescaleSeconds, 60.0));
        stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] =
            retainedFlux > 1.0e-6 ? static_cast<float>(retainedFlux) : 0.0F;
    }
}

struct GroupedSpeciesSources {
    std::vector<std::size_t> sourceIndices;
    double totalVolumeCubicMeters = 0.0;
    double weightedSolidusKelvin = 0.0;
    double weightedLiquidusKelvin = 0.0;
    double weightedDensity = 0.0;
    double weightedLogViscosity = 0.0;
    double weightedSpecificHeat = 0.0;
    double weightedLatentHeat = 0.0;
    double weightedEmissivity = 0.0;
    double weightedSpreadDurationSeconds = 0.0;
};

[[nodiscard]] SurfaceFluidRheologyParameters finalizeGroupRheology(const GroupedSpeciesSources& group,
                                                                   double lockupFraction) noexcept {
    const double inverseVolume = 1.0 / std::max(group.totalVolumeCubicMeters, 1.0e-30);
    SurfaceFluidRheologyParameters rheology{};
    rheology.solidusTemperatureKelvin = std::max(group.weightedSolidusKelvin * inverseVolume, 1.0);
    rheology.liquidusTemperatureKelvin =
        std::max(group.weightedLiquidusKelvin * inverseVolume, rheology.solidusTemperatureKelvin);
    rheology.lockupCrystalFraction = lockupFraction;
    const double meltingBandKelvin = rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin;
    rheology.lockupTemperatureKelvin = meltingBandKelvin > 0.0
                                           ? (rheology.liquidusTemperatureKelvin - lockupFraction * meltingBandKelvin)
                                           : rheology.solidusTemperatureKelvin;
    rheology.fluidDensityKilogramsPerCubicMeter = std::max(group.weightedDensity * inverseVolume, 1.0);
    rheology.liquidViscosityPascalSeconds = std::max(std::exp(group.weightedLogViscosity * inverseVolume), 1.0e-6);
    rheology.specificHeatJoulesPerKilogramKelvin = std::max(group.weightedSpecificHeat * inverseVolume, 100.0);
    rheology.latentHeatOfFusionJoulesPerKilogram = std::max(group.weightedLatentHeat * inverseVolume, 0.0);
    rheology.effectiveHeatCapacityJoulesPerKilogramKelvin =
        rheology.specificHeatJoulesPerKilogramKelvin +
        (meltingBandKelvin > 0.0 ? (rheology.latentHeatOfFusionJoulesPerKilogram / meltingBandKelvin) : 0.0);
    rheology.thermalEmissivity = std::clamp(group.weightedEmissivity * inverseVolume, 0.1, 1.0);
    return rheology;
}

void commitDepositedSurfaceFluidCell(const SpeciesPropertyLookup& lookup,
                                     const SurfaceFluidRheologyParameters& rheology, std::uint8_t fluidSpeciesKey,
                                     std::uint32_t cellIndex, double depositedThickness,
                                     double initialFluidTemperatureKelvin, double stepDurationSeconds,
                                     CrustalSurfaceState& stateInOut) noexcept {
    stateInOut.emplacedSurfaceFluidThicknessMeters[cellIndex] += static_cast<float>(depositedThickness);

    const double existingCap =
        std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellIndex]), 0.0);
    if (existingCap > surfaceCapBurialTransferThresholdMeters) {
        const double buriedThickness = existingCap - surfaceCapBurialTransferThresholdMeters;
        const std::uint8_t capPrimaryKey = stateInOut.layerPrimarySpeciesKeys[surfaceCapLayerIndex][cellIndex];
        const std::uint32_t burialLayer = resolveBurialTargetLayerIndex(lookup, capPrimaryKey);
        const double existingTarget =
            std::max(static_cast<double>(stateInOut.layerThicknessMeters[burialLayer][cellIndex]), 0.0);
        mixLayerComposition(
            stateInOut, burialLayer, cellIndex, existingTarget, buriedThickness, capPrimaryKey,
            stateInOut.layerSecondarySpeciesKeys[surfaceCapLayerIndex][cellIndex],
            static_cast<double>(stateInOut.layerSecondaryFractionBytes[surfaceCapLayerIndex][cellIndex]) / 255.0);
        stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellIndex] =
            static_cast<float>(surfaceCapBurialTransferThresholdMeters);
    }
    const double retainedCap =
        std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellIndex]), 0.0);
    mixLayerComposition(stateInOut, surfaceCapLayerIndex, cellIndex, retainedCap, depositedThickness, fluidSpeciesKey,
                        0U, 0.0);

    // Strict area- and duration-averaged Stefan-Boltzmann radiative heat flux bounded by deposited
    // sensible + phase-change enthalpy and blackbody emission at initialFluidTemperatureKelvin.
    if (stepDurationSeconds > 0.0) {
        const double ambientSkin =
            std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 1.0);
        const double excessTemperature = std::max(initialFluidTemperatureKelvin - ambientSkin, 0.0);
        const double sourceLiquidFraction = computeFluidLiquidFraction(
            initialFluidTemperatureKelvin, rheology.solidusTemperatureKelvin, rheology.liquidusTemperatureKelvin);
        const double ambientLiquidFraction = computeFluidLiquidFraction(ambientSkin, rheology.solidusTemperatureKelvin,
                                                                        rheology.liquidusTemperatureKelvin);
        const double solidifiedFraction = std::max(sourceLiquidFraction - ambientLiquidFraction, 0.0);
        const double specificEnthalpyRelease = rheology.specificHeatJoulesPerKilogramKelvin * excessTemperature +
                                               rheology.latentHeatOfFusionJoulesPerKilogram * solidifiedFraction;
        const double deliveredHeatFlux =
            (depositedThickness * rheology.fluidDensityKilogramsPerCubicMeter * specificEnthalpyRelease) /
            stepDurationSeconds;
        const double blackbodyCeilingFlux =
            rheology.thermalEmissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
            std::max(0.0,
                     computeFourthPowerValue(initialFluidTemperatureKelvin) - computeFourthPowerValue(ambientSkin));
        const double realizedHeatFlux = std::min(deliveredHeatFlux, blackbodyCeilingFlux);
        if (realizedHeatFlux > 0.0) {
            stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] += static_cast<float>(realizedHeatFlux);
        }
    }
}

} // namespace

SurfaceFluidTransportSummary evolveSurfaceFluidTransport(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                         const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                                                         const SpeciesPropertyLookup& lookup,
                                                         std::span<const SurfaceFluidSourceRecord> fluidSources,
                                                         std::span<const double> surfaceGravityMetersPerSecondSquared,
                                                         double stepDurationSeconds,
                                                         const CrustalSurfaceConfiguration& configuration,
                                                         CrustalSurfaceState& stateInOut) {
    SurfaceFluidTransportSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;

    decayResidualSurfaceFluidHeatFlux(cellCount, stepDurationSeconds, stateInOut);
    if (fluidSources.empty()) {
        return summary;
    }

    // Pass 1 (order-independent over disjoint mantle columns): apply basal subsidence, condense exsolved volatiles,
    // and partition emerging mobile fluid sources by species for simultaneous joint gravity-current coupling.
    std::vector<SurfaceFluidPermeabilityDistribution> distributions(fluidSources.size());
    std::map<std::uint8_t, GroupedSpeciesSources> groupsBySpecies;
    for (std::size_t sourceIndex = 0U; sourceIndex < fluidSources.size(); ++sourceIndex) {
        const auto& record = fluidSources[sourceIndex];
        if (record.mantleColumnIndex >= mapping.mantleColumnCount) {
            continue;
        }
        const std::uint32_t childBegin = mapping.surfaceChildrenOffsetsByMantleColumn[record.mantleColumnIndex];
        const std::uint32_t childEnd = mapping.surfaceChildrenOffsetsByMantleColumn[record.mantleColumnIndex + 1U];
        const std::span<const std::uint32_t> childCells(mapping.surfaceChildrenByMantleColumn.data() + childBegin,
                                                        childEnd - childBegin);
        if (childCells.empty()) {
            continue;
        }

        const double basalReturnFraction = std::clamp(record.basalReturnFraction, 0.0, 0.49);
        if (basalReturnFraction > 0.0) {
            const double retentionFactor = 1.0 - basalReturnFraction;
            for (const std::uint32_t childCell : childCells) {
                stateInOut.layerThicknessMeters[lowerCrustLayerIndex][childCell] = static_cast<float>(
                    std::max(static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][childCell]),
                             0.0) *
                    retentionFactor);
            }
        }

        distributions[sourceIndex] = distributeBuoyantFluidByPermeability(surfaceGrid, childCells, stateInOut);
        summary.totalCondensedVolatileVolumeCubicMeters += condenseExsolvedVolatilePhase(
            surfaceGrid, radiusSquaredSquareMeters, distributions[sourceIndex], record, stateInOut);

        if (record.emergingFluidVolumeCubicMeters > 0.0 && !distributions[sourceIndex].sourceCells.empty()) {
            const std::uint8_t speciesKey =
                static_cast<std::uint8_t>(std::min<std::uint32_t>(record.dominantFluidComponent, 255U));
            auto& group = groupsBySpecies[speciesKey];
            const double volume = record.emergingFluidVolumeCubicMeters;
            group.sourceIndices.push_back(sourceIndex);
            group.totalVolumeCubicMeters += volume;
            group.weightedSolidusKelvin += volume * std::max(record.solidusTemperatureKelvin, 1.0);
            group.weightedLiquidusKelvin +=
                volume * std::max(record.liquidusTemperatureKelvin, std::max(record.solidusTemperatureKelvin, 1.0));
            group.weightedDensity += volume * std::max(record.fluidDensityKilogramsPerCubicMeter, 1.0);
            group.weightedLogViscosity += volume * std::log(std::max(record.liquidViscosityPascalSeconds, 1.0e-6));
            group.weightedSpecificHeat += volume * std::max(record.specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
            group.weightedLatentHeat += volume * std::max(record.latentHeatOfFusionJoulesPerKilogram, 0.0);
            group.weightedEmissivity += volume * std::clamp(record.thermalEmissivity, 0.1, 1.0);
            const double spreadDuration = record.remainingCoolingDurationSeconds > 0.0
                                              ? record.remainingCoolingDurationSeconds
                                              : stepDurationSeconds;
            group.weightedSpreadDurationSeconds += volume * spreadDuration;
        }
    }

    if (groupsBySpecies.empty()) {
        return summary;
    }

    // Pass 2: solve all simultaneous buoyant sources of each fluid species jointly in ONE coupled L_surface pass.
    SurfaceFluidTransportWorkspace workspace{
        .thicknessMeters = std::vector<double>(cellCount, 0.0),
        .temperatureKelvin = std::vector<double>(cellCount, 0.0),
        .sourceTemperatureKelvin = std::vector<double>(cellCount, 0.0),
        .outflowVolumeCubicMeters = std::vector<double>(cellCount, 0.0),
        .inflowVolumeCubicMeters = std::vector<double>(cellCount, 0.0),
        .incomingEnthalpy = std::vector<double>(cellCount, 0.0),
        .incomingSourceEnthalpy = std::vector<double>(cellCount, 0.0),
        .effectiveViscosityPascalSeconds = std::vector<double>(cellCount, 1.0),
        .outflowRateCubicMetersPerSecond = std::vector<double>(cellCount, 0.0),
        .activeStamp = std::vector<std::uint32_t>(cellCount, 0U),
    };
    const double lockupFraction = std::clamp(configuration.surfaceFluidLockupCrystalFraction, 0.25, 0.90);

    for (const auto& [speciesKey, group] : groupsBySpecies) {
        summary.totalRequestedFluidVolumeCubicMeters += group.totalVolumeCubicMeters;
        ++workspace.stampCounter;
        workspace.activeCells.clear();

        for (const std::size_t sourceIndex : group.sourceIndices) {
            const auto& record = fluidSources[sourceIndex];
            const auto& distribution = distributions[sourceIndex];
            const double initialFluidTemperatureKelvin = std::max(record.sourceFluidTemperatureKelvin, 1.0);
            for (std::size_t slot = 0U; slot < distribution.sourceCells.size(); ++slot) {
                const std::uint32_t cellIndex = distribution.sourceCells[slot];
                const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                if (!(cellArea > 0.0)) {
                    continue;
                }
                const double addedThickness =
                    (record.emergingFluidVolumeCubicMeters * distribution.sourceWeights[slot]) / cellArea;
                const double existingThickness = workspace.thicknessMeters[cellIndex];
                const double combinedThickness = existingThickness + addedThickness;
                if (combinedThickness > 0.0) {
                    const double blendedTemperature = (existingThickness * workspace.temperatureKelvin[cellIndex] +
                                                       addedThickness * initialFluidTemperatureKelvin) /
                                                      combinedThickness;
                    workspace.thicknessMeters[cellIndex] = combinedThickness;
                    workspace.temperatureKelvin[cellIndex] = blendedTemperature;
                    workspace.sourceTemperatureKelvin[cellIndex] = blendedTemperature;
                }
                if (workspace.activeStamp[cellIndex] != workspace.stampCounter) {
                    workspace.activeStamp[cellIndex] = workspace.stampCounter;
                    workspace.activeCells.push_back(cellIndex);
                }
            }
        }

        const SurfaceFluidRheologyParameters rheology = finalizeGroupRheology(group, lockupFraction);
        const double maximumSpreadTimeSeconds =
            group.weightedSpreadDurationSeconds / std::max(group.totalVolumeCubicMeters, 1.0e-30);
        static_cast<void>(advanceSurfaceFluidGravityCurrent(
            surfaceGrid, planetRadiusMeters, radiusSquaredSquareMeters, rheology, surfaceGravityMetersPerSecondSquared,
            maximumSpreadTimeSeconds, configuration, stateInOut, workspace));

        for (const std::uint32_t cellIndex : workspace.activeCells) {
            const double depositedThickness = workspace.thicknessMeters[cellIndex];
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            if (depositedThickness > 0.0 && cellArea > 0.0) {
                summary.totalEmplacedFluidVolumeCubicMeters += depositedThickness * cellArea;
                ++summary.wettedCellCount;
                commitDepositedSurfaceFluidCell(lookup, rheology, speciesKey, cellIndex, depositedThickness,
                                                workspace.sourceTemperatureKelvin[cellIndex], stepDurationSeconds,
                                                stateInOut);
            }
            workspace.thicknessMeters[cellIndex] = 0.0;
            workspace.temperatureKelvin[cellIndex] = 0.0;
            workspace.sourceTemperatureKelvin[cellIndex] = 0.0;
            workspace.outflowVolumeCubicMeters[cellIndex] = 0.0;
            workspace.inflowVolumeCubicMeters[cellIndex] = 0.0;
            workspace.incomingEnthalpy[cellIndex] = 0.0;
            workspace.incomingSourceEnthalpy[cellIndex] = 0.0;
        }
    }

    if (summary.totalRequestedFluidVolumeCubicMeters > 0.0) {
        summary.relativeVolumeConservationError =
            std::abs(summary.totalEmplacedFluidVolumeCubicMeters - summary.totalRequestedFluidVolumeCubicMeters) /
            summary.totalRequestedFluidVolumeCubicMeters;
    }
    return summary;
}

} // namespace derivean::simulation::crustalSurface
