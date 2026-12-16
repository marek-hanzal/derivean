#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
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

    advectSkinEnergyAnomaliesConservatively(graph, workspace, preStepSnapshot);

    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);
    constexpr double stefanBoltzmann = simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    std::vector<ChunkThermalSkinAccumulators> chunkResults(chunkCount);

    const auto evaluateChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginIndex = chunkIndex * parallelCellChunkSize;
        const std::size_t endIndex = std::min(beginIndex + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkRadiated{};
        world::CompensatedSum chunkSolar{};
        world::CompensatedSum chunkConduction{};
        world::CompensatedSum chunkSolidified{};

        for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
            auto& cell = patch.state.cells[cellIndex];
            const double area = graph.cellAreasSquareMeters[cellIndex];
            const double nextMass = cell.densityKilogramsPerCubicMeter * cell.mobileDepthMeters * area;

            if (cell.mobileDepthMeters > configuration.wettingThresholdMeters && nextMass > 0.0) {
                const double skinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
                const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
                const double bulkMass = std::max(0.0, nextMass - skinMass);
                const double advectedBulkSpecificEnergy =
                    computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
                const double totalColumnEnergy =
                    nextMass * advectedBulkSpecificEnergy + preStepSnapshot.advectedSkinAnomaliesJoules[cellIndex];
                const double minimumSpecificEnergy =
                    computeCellSpecificInternalEnergyJoulesPerKilogram(cell, configuration.spaceTemperatureKelvin);
                const double rawSkinSpecificEnergy =
                    skinMass > 0.0 ? (advectedBulkSpecificEnergy +
                                      preStepSnapshot.advectedSkinAnomaliesJoules[cellIndex] / skinMass)
                                   : advectedBulkSpecificEnergy;
                const double clampedSkinSpecificEnergy =
                    std::clamp(rawSkinSpecificEnergy, minimumSpecificEnergy, advectedBulkSpecificEnergy);
                const double preSkinEnergy = skinMass * clampedSkinSpecificEnergy;
                const double preBulkEnergy = totalColumnEnergy - preSkinEnergy;

                double initialSkinTemperature = cell.temperatureKelvin;
                double initialBulkTemperature = cell.temperatureKelvin;
                double unusedLiquidFraction = 0.0;
                recoverCellTemperatureAndLiquidFraction(cell, clampedSkinSpecificEnergy, initialSkinTemperature,
                                                        unusedLiquidFraction);
                if (bulkMass > 0.0) {
                    recoverCellTemperatureAndLiquidFraction(cell, preBulkEnergy / bulkMass, initialBulkTemperature,
                                                            unusedLiquidFraction);
                }

                const std::uint32_t row = side > 0U ? static_cast<std::uint32_t>(cellIndex / side) : 0U;
                const std::uint32_t column = side > 0U ? static_cast<std::uint32_t>(cellIndex % side) : 0U;
                const double renewalRatePerSecond = evaluateCellKinematicSkinRenewalRatePerSecond(
                    patch, row, column, preStepSnapshot.surfaceElevationsMeters[cellIndex], substepSeconds);
                const double conductiveLayerMeters =
                    std::max(1.0e-6, std::min(defaultRadiativeConductiveBoundaryLayerMeters, cell.mobileDepthMeters));
                const double conductiveConductance =
                    std::max(0.0, cell.thermalConductivityWattsPerMeterKelvin) / conductiveLayerMeters;
                const double upwellingConductance = cell.densityKilogramsPerCubicMeter *
                                                    std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0) *
                                                    skinThickness * renewalRatePerSecond;
                const double exchangeConductance = conductiveConductance + upwellingConductance;

                const CoupledTwoLayerThermalResult solved = solveCoupledTwoLayerCellTemperatures(
                    cell, bulkMass, skinMass, area, substepSeconds, preBulkEnergy, preSkinEnergy, exchangeConductance,
                    configuration.spaceTemperatureKelvin, initialBulkTemperature, initialSkinTemperature);
                cell.temperatureKelvin = solved.bulkTemperatureKelvin;
                cell.liquidMassFraction = evaluateCellLiquidFraction(
                    cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
                patch.cellSkinTemperaturesKelvin[cellIndex] = solved.skinTemperatureKelvin;

                const double areaStep = area * substepSeconds;
                world::accumulate(chunkRadiated,
                                  std::max(0.0, cell.surfaceEmissivity) * stefanBoltzmann *
                                      (fourthPower(solved.skinTemperatureKelvin) - spaceTemperatureFourth) * areaStep);
                world::accumulate(chunkSolar, (1.0 - std::clamp(cell.surfaceAlbedo, 0.0, 1.0)) *
                                                  std::max(0.0, cell.solarIrradianceWattsPerSquareMeter) * areaStep);
                world::accumulate(chunkConduction,
                                  std::max(0.0, cell.substrateConductanceWattsPerSquareMeterKelvin) *
                                      (cell.substrateTemperatureKelvin - solved.bulkTemperatureKelvin) * areaStep);
            } else {
                if (configuration.coolDryBedSurface || cell.accretedBedThicknessMeters > 0.0) {
                    const double drySkinMeters = configuration.minimumSurfaceThermalSkinMeters > 0.0
                                                     ? configuration.minimumSurfaceThermalSkinMeters
                                                     : defaultSolidBedThermalSkinMeters;
                    const double drySkinMass = cell.densityKilogramsPerCubicMeter * drySkinMeters * area;
                    const double initialDryEnergy =
                        drySkinMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
                    cell.temperatureKelvin = solveImplicitCellTemperatureKelvin(
                        cell, drySkinMass, area, substepSeconds, initialDryEnergy, configuration.spaceTemperatureKelvin,
                        cell.temperatureKelvin);
                    cell.liquidMassFraction = evaluateCellLiquidFraction(
                        cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
                }
                patch.cellSkinTemperaturesKelvin[cellIndex] = cell.temperatureKelvin;
            }

            if (configuration.enablePhaseExchange) {
                double solidifiedVolume = 0.0;
                applyConservativePhaseTransfer(cell, area, substepSeconds, configuration, solidifiedVolume);
                if (cell.mobileDepthMeters <= configuration.wettingThresholdMeters) {
                    patch.cellSkinTemperaturesKelvin[cellIndex] = cell.temperatureKelvin;
                }
                world::accumulate(chunkSolidified, solidifiedVolume);
            }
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
