#include "crustal-surface/fn/EmplaceViscousVolcanicLava.hpp"

#include "crustal-surface/fn/SelectVolcanicVentCells.hpp"
#include "crustal-surface/fn/SpreadViscousLavaFlow.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double stefanBoltzmannConstant = 5.670374419e-8;
constexpr double surfaceCapBurialTransferThresholdMeters = 2000.0;

} // namespace

LavaEmplacementSummary emplaceViscousVolcanicLava(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
    std::span<const crustalTectonics::VolcanicColumnEruptionRecord> eruptions,
    std::span<const double> surfaceGravityMetersPerSecondSquared, double stepDurationSeconds,
    const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut) {
    LavaEmplacementSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double activeTemperature = static_cast<double>(stateInOut.activeLavaTemperatureKelvin[cellIndex]);
        if (!(activeTemperature > 0.0)) {
            continue;
        }
        const double ambientSkin =
            std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
        const double cooled = coolLavaTemperatureRadiatively(
            activeTemperature, ambientSkin,
            std::max(static_cast<double>(stateInOut.volcanicLavaThicknessMeters[cellIndex]), 1.0), 2950.0, 1150.0, 0.92,
            configuration.lavaRadiativeExposedCrustFraction, stepDurationSeconds);
        stateInOut.activeLavaTemperatureKelvin[cellIndex] =
            (cooled > ambientSkin + 5.0) ? static_cast<float>(cooled) : 0.0F;
    }
    if (eruptions.empty()) {
        return summary;
    }

    LavaSpreadingWorkspace workspace{
        .thicknessMeters = std::vector<double>(cellCount, 0.0),
        .temperatureKelvin = std::vector<double>(cellCount, 0.0),
        .outflowVolumeCubicMeters = std::vector<double>(cellCount, 0.0),
        .inflowVolumeCubicMeters = std::vector<double>(cellCount, 0.0),
        .incomingEnthalpy = std::vector<double>(cellCount, 0.0),
        .viscosityPascalSeconds = std::vector<double>(cellCount, 1.0),
        .outflowRateCubicMetersPerSecond = std::vector<double>(cellCount, 0.0),
        .activeStamp = std::vector<std::uint32_t>(cellCount, 0U),
    };
    const double lockupFraction = std::clamp(configuration.lavaLockupCrystalFraction, 0.25, 0.90);

    for (const auto& record : eruptions) {
        if (!(record.eruptedVolumeCubicMeters > 0.0) || record.columnIndex >= mapping.mantleColumnCount) {
            continue;
        }
        summary.totalRequestedVolumeCubicMeters += record.eruptedVolumeCubicMeters;
        ++workspace.stampCounter;
        workspace.activeCells.clear();

        const std::uint32_t childBegin = mapping.surfaceChildrenOffsetsByMantleColumn[record.columnIndex];
        const std::uint32_t childEnd = mapping.surfaceChildrenOffsetsByMantleColumn[record.columnIndex + 1U];
        const std::span<const std::uint32_t> childCells(mapping.surfaceChildrenByMantleColumn.data() + childBegin,
                                                        childEnd - childBegin);
        const auto vent = selectContinuousTensorVentCells(surfaceGrid, planetRadiusMeters, childCells, stateInOut);
        if (vent.isLinearFissure) {
            ++summary.fissureEruptionCount;
        }

        LavaRheologyParameters rheology{};
        rheology.solidusKelvin = std::max(record.lavaSolidusTemperatureKelvin, 300.0);
        rheology.liquidusKelvin = std::max(record.lavaLiquidusTemperatureKelvin, rheology.solidusKelvin + 20.0);
        rheology.lockupCrystalFraction = lockupFraction;
        rheology.lockupTemperatureKelvin =
            rheology.liquidusKelvin - lockupFraction * (rheology.liquidusKelvin - rheology.solidusKelvin);
        rheology.lavaDensityKilogramsPerCubicMeter = std::max(record.lavaDensityKilogramsPerCubicMeter, 500.0);
        rheology.liquidViscosityPascalSeconds = std::max(record.lavaLiquidViscosityPascalSeconds, 1.0e-2);
        rheology.specificHeatJoulesPerKilogramKelvin =
            std::max(record.lavaSpecificHeatCapacityJoulesPerKilogramKelvin, 200.0);
        rheology.effectiveHeatCapacityJoulesPerKilogramKelvin =
            rheology.specificHeatJoulesPerKilogramKelvin +
            record.lavaLatentHeatOfFusionJoulesPerKilogram / (rheology.liquidusKelvin - rheology.solidusKelvin);
        rheology.emissivity = std::clamp(record.lavaEmissivity, 0.2, 1.0);
        const double magmaTemperature =
            std::max(record.eruptedMagmaTemperatureKelvin, rheology.lockupTemperatureKelvin + 25.0);

        for (std::size_t slot = 0U; slot < vent.ventCells.size(); ++slot) {
            const std::uint32_t cell = vent.ventCells[slot];
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            if (!(cellArea > 0.0)) {
                continue;
            }
            workspace.thicknessMeters[cell] = (record.eruptedVolumeCubicMeters * vent.ventWeights[slot]) / cellArea;
            workspace.temperatureKelvin[cell] = magmaTemperature;
            workspace.activeStamp[cell] = workspace.stampCounter;
            workspace.activeCells.push_back(cell);
        }

        const double maximumSpreadTimeSeconds =
            record.remainingCoolingDurationSeconds > 0.0 ? record.remainingCoolingDurationSeconds : stepDurationSeconds;
        const double elapsedSpreadSeconds = runHuppertLavaSpreading(
            surfaceGrid, planetRadiusMeters, radiusSquared, rheology, surfaceGravityMetersPerSecondSquared,
            maximumSpreadTimeSeconds, configuration, stateInOut, workspace);

        const std::uint8_t lavaSpeciesKey =
            static_cast<std::uint8_t>(std::min<std::uint32_t>(record.dominantLavaComponent, 255U));
        const double remainingPostSpreadSeconds =
            std::max(0.0, record.remainingCoolingDurationSeconds - elapsedSpreadSeconds);
        for (std::uint32_t cell : workspace.activeCells) {
            const double depositedThickness = workspace.thicknessMeters[cell];
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            if (depositedThickness > 0.0 && cellArea > 0.0) {
                summary.totalEmplacedVolumeCubicMeters += depositedThickness * cellArea;
                ++summary.wettedCellCount;
                stateInOut.volcanicLavaThicknessMeters[cell] += static_cast<float>(depositedThickness);

                const double existingCap =
                    std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cell]), 0.0);
                if (existingCap > surfaceCapBurialTransferThresholdMeters) {
                    const double buriedThickness = existingCap - surfaceCapBurialTransferThresholdMeters;
                    const double existingUpper =
                        std::max(static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][cell]), 0.0);
                    mixLayerComposition(
                        stateInOut, upperCrustLayerIndex, cell, existingUpper, buriedThickness,
                        stateInOut.layerPrimarySpeciesKeys[surfaceCapLayerIndex][cell],
                        stateInOut.layerSecondarySpeciesKeys[surfaceCapLayerIndex][cell],
                        static_cast<double>(stateInOut.layerSecondaryFractionBytes[surfaceCapLayerIndex][cell]) /
                            255.0);
                    stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cell] =
                        static_cast<float>(surfaceCapBurialTransferThresholdMeters);
                }
                const double retainedCap =
                    std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cell]), 0.0);
                mixLayerComposition(stateInOut, surfaceCapLayerIndex, cell, retainedCap, depositedThickness,
                                    lavaSpeciesKey, 0U, 0.0);

                const double ambientSkin =
                    std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cell]), 100.0);
                const double transientTemperature = coolLavaTemperatureRadiatively(
                    workspace.temperatureKelvin[cell], ambientSkin, std::max(depositedThickness, 0.25),
                    rheology.lavaDensityKilogramsPerCubicMeter, rheology.effectiveHeatCapacityJoulesPerKilogramKelvin,
                    rheology.emissivity, configuration.lavaRadiativeExposedCrustFraction, remainingPostSpreadSeconds);
                const double magmaHeatFlux = stepDurationSeconds > 0.0
                                                 ? ((depositedThickness * rheology.lavaDensityKilogramsPerCubicMeter *
                                                     (rheology.specificHeatJoulesPerKilogramKelvin *
                                                          std::max(magmaTemperature - rheology.solidusKelvin, 0.0) +
                                                      record.lavaLatentHeatOfFusionJoulesPerKilogram)) /
                                                    stepDurationSeconds)
                                                 : 0.0;
                const double sustainedRadiativeTemperature = std::min(
                    magmaTemperature,
                    std::pow(computeFourthPowerValue(ambientSkin) +
                                 magmaHeatFlux / std::max(rheology.emissivity * stefanBoltzmannConstant, 1.0e-12),
                             0.25));
                const double effectiveActiveTemperature = std::max(transientTemperature, sustainedRadiativeTemperature);
                if (effectiveActiveTemperature > ambientSkin + 5.0) {
                    stateInOut.activeLavaTemperatureKelvin[cell] = static_cast<float>(std::max(
                        static_cast<double>(stateInOut.activeLavaTemperatureKelvin[cell]), effectiveActiveTemperature));
                }
            }
            workspace.thicknessMeters[cell] = 0.0;
            workspace.temperatureKelvin[cell] = 0.0;
            workspace.outflowVolumeCubicMeters[cell] = 0.0;
            workspace.inflowVolumeCubicMeters[cell] = 0.0;
            workspace.incomingEnthalpy[cell] = 0.0;
        }
        condenseVolcanicVolatileApron(surfaceGrid, radiusSquared, vent, record, stateInOut);
    }

    if (summary.totalRequestedVolumeCubicMeters > 0.0) {
        summary.relativeVolumeConservationError =
            std::abs(summary.totalEmplacedVolumeCubicMeters - summary.totalRequestedVolumeCubicMeters) /
            summary.totalRequestedVolumeCubicMeters;
    }
    return summary;
}

} // namespace derivean::simulation::crustalSurface
