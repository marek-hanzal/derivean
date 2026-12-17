// Cohesive single-tile two-layer radiative/conductive/convective thermal-skin solver (~255 lines): implicit
// bulk+skin coupling, Stefan-Boltzmann radiation, conductive crust thickening, and optional phase exchange.
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/EvaluateConvectiveCrustFoundering.hpp"
#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

struct ChunkThermalSkinAccumulators {
    double radiatedEnergyJoules = 0.0;
    double absorbedSolarEnergyJoules = 0.0;
    double substrateConductionEnergyJoules = 0.0;
    double netSolidifiedVolumeCubicMeters = 0.0;
};

[[nodiscard]] double fourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

} // namespace

CellRadiativeSkinOutcome advanceSingleCellRadiativeSurfaceSkin(
    SurfaceFlowCellState& cellInOut, double& skinTemperatureKelvinInOut, double cellAreaSquareMeters,
    double advectedSkinAnomalyJoules, double renewalRatePerSecond, double substepSeconds,
    const SurfaceFlowConfiguration& configuration, double conductiveBoundaryLayerMeters) noexcept {
    CellRadiativeSkinOutcome outcome{};
    const double nextMass =
        cellInOut.densityKilogramsPerCubicMeter * cellInOut.mobileDepthMeters * cellAreaSquareMeters;

    if (cellInOut.mobileDepthMeters > configuration.wettingThresholdMeters && nextMass > 0.0) {
        const double skinThickness = computeRadiativeSkinThicknessMetersInline(cellInOut.mobileDepthMeters);
        const double skinMass = cellInOut.densityKilogramsPerCubicMeter * skinThickness * cellAreaSquareMeters;
        const double bulkMass = std::max(0.0, nextMass - skinMass);
        const double advectedBulkSpecificEnergy =
            computeCellSpecificInternalEnergyInline(cellInOut, cellInOut.temperatureKelvin);
        const double totalColumnEnergy = nextMass * advectedBulkSpecificEnergy + advectedSkinAnomalyJoules;
        const double minimumSpecificEnergy =
            computeCellSpecificInternalEnergyInline(cellInOut, configuration.spaceTemperatureKelvin);
        const double rawSkinSpecificEnergy = skinMass > 0.0
                                                 ? (advectedBulkSpecificEnergy + advectedSkinAnomalyJoules / skinMass)
                                                 : advectedBulkSpecificEnergy;
        const double clampedSkinSpecificEnergy =
            std::clamp(rawSkinSpecificEnergy, minimumSpecificEnergy, advectedBulkSpecificEnergy);
        const double preSkinEnergy = skinMass * clampedSkinSpecificEnergy;
        const double preBulkEnergy = totalColumnEnergy - preSkinEnergy;

        double initialSkinTemperature = cellInOut.temperatureKelvin;
        double initialBulkTemperature = cellInOut.temperatureKelvin;
        double unusedLiquidFraction = 0.0;
        recoverCellTemperatureAndLiquidFractionInline(cellInOut, clampedSkinSpecificEnergy, initialSkinTemperature,
                                                      unusedLiquidFraction);
        if (bulkMass > 0.0) {
            recoverCellTemperatureAndLiquidFractionInline(cellInOut, preBulkEnergy / bulkMass, initialBulkTemperature,
                                                          unusedLiquidFraction);
        }

        const double effectiveBoundaryLayerMeters =
            (std::isfinite(conductiveBoundaryLayerMeters) && conductiveBoundaryLayerMeters > 0.0)
                ? conductiveBoundaryLayerMeters
                : defaultRadiativeConductiveBoundaryLayerMeters;
        const double conductiveLayerMeters =
            std::max(1.0e-6, std::min(effectiveBoundaryLayerMeters, cellInOut.mobileDepthMeters));
        const double conductiveConductance =
            std::max(0.0, cellInOut.thermalConductivityWattsPerMeterKelvin) / conductiveLayerMeters;
        const double upwellingConductance = cellInOut.densityKilogramsPerCubicMeter *
                                            std::max(cellInOut.specificHeatCapacityJoulesPerKilogramKelvin, 1.0) *
                                            skinThickness * renewalRatePerSecond;
        const double exchangeConductance = conductiveConductance + upwellingConductance;

        const CoupledTwoLayerThermalResult solved = solveCoupledTwoLayerCellTemperatures(
            cellInOut, bulkMass, skinMass, cellAreaSquareMeters, substepSeconds, preBulkEnergy, preSkinEnergy,
            exchangeConductance, configuration.spaceTemperatureKelvin, initialBulkTemperature, initialSkinTemperature);
        cellInOut.temperatureKelvin = solved.bulkTemperatureKelvin;
        cellInOut.liquidMassFraction = evaluateCellLiquidFractionInline(
            cellInOut.temperatureKelvin, cellInOut.solidusTemperatureKelvin, cellInOut.liquidusTemperatureKelvin);
        skinTemperatureKelvinInOut = solved.skinTemperatureKelvin;

        const double areaStep = cellAreaSquareMeters * substepSeconds;
        constexpr double stefanBoltzmann = simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
        const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);
        outcome.radiatedEnergyJoules = std::max(0.0, cellInOut.surfaceEmissivity) * stefanBoltzmann *
                                       (fourthPower(solved.skinTemperatureKelvin) - spaceTemperatureFourth) * areaStep;
        outcome.absorbedSolarEnergyJoules = (1.0 - std::clamp(cellInOut.surfaceAlbedo, 0.0, 1.0)) *
                                            std::max(0.0, cellInOut.solarIrradianceWattsPerSquareMeter) * areaStep;
        outcome.substrateConductionEnergyJoules =
            std::max(0.0, cellInOut.substrateConductanceWattsPerSquareMeterKelvin) *
            (cellInOut.substrateTemperatureKelvin - solved.bulkTemperatureKelvin) * areaStep;
    } else {
        if (configuration.coolDryBedSurface || cellInOut.accretedBedThicknessMeters > 0.0) {
            const double drySkinMeters = configuration.minimumSurfaceThermalSkinMeters > 0.0
                                             ? configuration.minimumSurfaceThermalSkinMeters
                                             : defaultSolidBedThermalSkinMeters;
            const double drySkinMass = cellInOut.densityKilogramsPerCubicMeter * drySkinMeters * cellAreaSquareMeters;
            const double initialDryEnergy =
                drySkinMass * computeCellSpecificInternalEnergyInline(cellInOut, cellInOut.temperatureKelvin);
            cellInOut.temperatureKelvin = solveImplicitCellTemperatureKelvin(
                cellInOut, drySkinMass, cellAreaSquareMeters, substepSeconds, initialDryEnergy,
                configuration.spaceTemperatureKelvin, cellInOut.temperatureKelvin);
            cellInOut.liquidMassFraction = evaluateCellLiquidFractionInline(
                cellInOut.temperatureKelvin, cellInOut.solidusTemperatureKelvin, cellInOut.liquidusTemperatureKelvin);
        }
        skinTemperatureKelvinInOut = cellInOut.temperatureKelvin;
    }

    if (configuration.enablePhaseExchange) {
        const double percolationThreshold = std::clamp(cellInOut.meltPercolationThreshold, 1.0e-6, 0.999);
        const bool needsFreeze =
            cellInOut.mobileDepthMeters > 0.0 && cellInOut.liquidMassFraction < percolationThreshold;
        const bool needsRemelt =
            cellInOut.accretedBedThicknessMeters > 0.0 && cellInOut.liquidMassFraction > percolationThreshold;
        if (needsFreeze || needsRemelt) {
            double solidifiedVolume = 0.0;
            applyConservativePhaseTransfer(cellInOut, cellAreaSquareMeters, substepSeconds, configuration,
                                           solidifiedVolume);
            if (cellInOut.mobileDepthMeters <= configuration.wettingThresholdMeters) {
                skinTemperatureKelvinInOut = cellInOut.temperatureKelvin;
            }
            outcome.netSolidifiedVolumeCubicMeters = solidifiedVolume;
        }
    }
    return outcome;
}

void advancePatchRadiativeSurfaceSkin(LocalSurfaceFlowPatch& patch, PreStepThermalSkinSnapshot& preStepSnapshot,
                                      const SurfaceFlowWorkspace& workspace, double substepSeconds,
                                      core::WorkQueue* workQueue, SurfaceFlowLedger& ledgerInOut) {
    if (!patch.sharedGraph || !(substepSeconds > 0.0)) {
        return;
    }
    const auto& graph = *patch.sharedGraph;
    const auto& configuration = patch.solverConfiguration;
    const std::size_t cellCount = patch.state.cells.size();
    const std::uint32_t side = patch.gridSideCells;
    if (patch.cellSkinTemperaturesKelvin.size() != cellCount) {
        patch.cellSkinTemperaturesKelvin.resize(cellCount);
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            patch.cellSkinTemperaturesKelvin[cellIndex] = patch.state.cells[cellIndex].temperatureKelvin;
        }
    }
    if (patch.cellCrustThicknessMeters.size() != cellCount) {
        patch.cellCrustThicknessMeters.assign(cellCount, defaultRadiativeConductiveBoundaryLayerMeters);
    }
    const bool hasDirections = patch.cellDirectionsUnit.size() == cellCount && patch.planetRadiusMeters > 0.0;
    const bool hasExpansivities = patch.cellThermalExpansivitiesPerKelvin.size() == cellCount;

    const double ambientSkinRatio =
        evaluateQuiescentAmbientSkinRatio(patch, patch.localElapsedSeconds, patch.completedCanonicalSubsteps);
    const ActiveTileConvectiveThermalSummary convectiveSummary = summarizeTileConvectiveTemperatures(
        patch, patch.state.cells, patch.cellSkinTemperaturesKelvin, patch.localElapsedSeconds);
    const LocalSurfaceFlowPatch* patchPointer = &patch;
    advectSkinEnergyAnomaliesConservatively(
        graph, workspace, preStepSnapshot, patch.state.cells, std::span<const double>(&ambientSkinRatio, 1U), cellCount,
        workQueue, std::span<const ActiveTileConvectiveThermalSummary>(&convectiveSummary, 1U),
        std::span<const LocalSurfaceFlowPatch* const>(&patchPointer, 1U), patch.localElapsedSeconds);

    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    std::vector<ChunkThermalSkinAccumulators> chunkResults(chunkCount);

    const auto evaluateChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginIndex = chunkIndex * parallelCellChunkSize;
        const std::size_t endIndex = std::min(beginIndex + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkRadiated{};
        world::CompensatedSum chunkSolar{};
        world::CompensatedSum chunkConduction{};
        world::CompensatedSum chunkSolidified{};

        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
            const std::uint32_t row = side > 0U ? static_cast<std::uint32_t>(cellIndex / side) : 0U;
            const std::uint32_t column = side > 0U ? static_cast<std::uint32_t>(cellIndex % side) : 0U;
            const double kinematicRenewalRatePerSecond = evaluateCellKinematicSkinRenewalRatePerSecond(
                patch, row, column, preStepSnapshot.surfaceElevationsMeters[cellIndex], substepSeconds);
            const double thermalExpansivity =
                hasExpansivities ? patch.cellThermalExpansivitiesPerKelvin[cellIndex] : 3.0e-5;
            const ConvectivePlateSample convectiveGeometry =
                cellIndex < patch.cellConvectivePlateSamples.size()
                    ? patch.cellConvectivePlateSamples[cellIndex]
                    : (hasDirections ? evaluateWorldConvectivePlateField(patch.cellDirectionsUnit[cellIndex],
                                                                         patch.planetRadiusMeters)
                                     : ConvectivePlateSample{});
            const ConvectiveCrustStepResult convectiveStep = advanceCellConvectiveCrustThicknessMeters(
                patch.state.cells[cellIndex], patch.cellSkinTemperaturesKelvin[cellIndex],
                patch.surfaceGravityMetersPerSecondSquared, thermalExpansivity, kinematicRenewalRatePerSecond,
                convectiveGeometry.riftWeight, convectiveGeometry.criticalCrustFactor, patch.localElapsedSeconds,
                substepSeconds, patch.enableAstronomicalForcing && hasDirections,
                patch.cellCrustThicknessMeters[cellIndex]);
            const double totalRenewalRatePerSecond =
                std::min(defaultMaximumSkinRenewalRatePerSecond,
                         kinematicRenewalRatePerSecond + convectiveStep.convectiveRenewalRatePerSecond);
            const CellRadiativeSkinOutcome cellOutcome = advanceSingleCellRadiativeSurfaceSkin(
                patch.state.cells[cellIndex], patch.cellSkinTemperaturesKelvin[cellIndex],
                graph.cellAreasSquareMeters[cellIndex], preStepSnapshot.advectedSkinAnomaliesJoules[cellIndex],
                totalRenewalRatePerSecond, substepSeconds, configuration,
                convectiveStep.effectiveConductiveLayerMeters);
            world::accumulate(chunkRadiated, cellOutcome.radiatedEnergyJoules);
            world::accumulate(chunkSolar, cellOutcome.absorbedSolarEnergyJoules);
            world::accumulate(chunkConduction, cellOutcome.substrateConductionEnergyJoules);
            world::accumulate(chunkSolidified, cellOutcome.netSolidifiedVolumeCubicMeters);
        }

        chunkResults[chunkIndex] = ChunkThermalSkinAccumulators{
            .radiatedEnergyJoules = world::combined(chunkRadiated),
            .absorbedSolarEnergyJoules = world::combined(chunkSolar),
            .substrateConductionEnergyJoules = world::combined(chunkConduction),
            .netSolidifiedVolumeCubicMeters = world::combined(chunkSolidified),
        };
    };

    if (workQueue == nullptr || chunkCount <= 1U) {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            evaluateChunk(chunkIndex);
        }
    } else {
        workQueue->runBatch(chunkCount, evaluateChunk);
    }

    world::CompensatedSum totalRadiated{};
    world::CompensatedSum totalSolar{};
    world::CompensatedSum totalConduction{};
    world::CompensatedSum totalSolidified{};
    for (const auto& chunkOutcome : chunkResults) {
        world::accumulate(totalRadiated, chunkOutcome.radiatedEnergyJoules);
        world::accumulate(totalSolar, chunkOutcome.absorbedSolarEnergyJoules);
        world::accumulate(totalConduction, chunkOutcome.substrateConductionEnergyJoules);
        world::accumulate(totalSolidified, chunkOutcome.netSolidifiedVolumeCubicMeters);
    }
    const double netSolidifiedVolume = world::combined(totalSolidified);
    ledgerInOut.radiatedEnergyJoules = world::combined(totalRadiated);
    ledgerInOut.absorbedSolarEnergyJoules = world::combined(totalSolar);
    ledgerInOut.substrateConductionEnergyJoules = world::combined(totalConduction);
    ledgerInOut.netSolidifiedVolumeCubicMeters = netSolidifiedVolume;
    ledgerInOut.finalMobileVolumeCubicMeters =
        std::max(0.0, ledgerInOut.finalMobileVolumeCubicMeters - netSolidifiedVolume);
}

} // namespace derivean::engine::surfaceFlowPatch
