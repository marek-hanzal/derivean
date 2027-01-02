#include "surface-flow/fn/SolveSurfaceFlowThermals.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"
#include "surface-flow/fn/SurfaceFlowThermalAdvection.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double fourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

void accumulateCellSurfaceThermalFluxes(const SurfaceFlowCellState& cell, double areaStepSquareMeterSeconds,
                                        double spaceTemperatureFourthKelvinFourth,
                                        world::CompensatedSum& radiatedEnergyOut, world::CompensatedSum& solarEnergyOut,
                                        world::CompensatedSum& conductionEnergyOut) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    world::accumulate(radiatedEnergyOut,
                      std::max(0.0, cell.surfaceEmissivity) * stefanBoltzmann *
                          (fourthPower(cell.temperatureKelvin) - spaceTemperatureFourthKelvinFourth) *
                          areaStepSquareMeterSeconds);
    world::accumulate(solarEnergyOut, (1.0 - std::clamp(cell.surfaceAlbedo, 0.0, 1.0)) *
                                          std::max(0.0, cell.solarIrradianceWattsPerSquareMeter) *
                                          areaStepSquareMeterSeconds);
    world::accumulate(conductionEnergyOut, std::max(0.0, cell.substrateConductanceWattsPerSquareMeterKelvin) *
                                               (cell.substrateTemperatureKelvin - cell.temperatureKelvin) *
                                               areaStepSquareMeterSeconds);
}

} // namespace

SurfaceFlowThermalOutcome evolveSurfaceFlowThermalsAndPhase(const SurfaceFlowGraph& graph, SurfaceFlowState& state,
                                                            double stepDurationSeconds,
                                                            const SurfaceFlowConfiguration& configuration,
                                                            SurfaceFlowWorkspace& workspace,
                                                            core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    const detail::SurfaceFlowAdvectionSummary advectionSummary =
        detail::advectSurfaceFlowMassAndThermalEnergy(graph, state, workspace, workQueue);

    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);
    constexpr std::size_t inlineChunkOutcomeCapacity = 64U;
    std::array<SurfaceFlowThermalOutcome, inlineChunkOutcomeCapacity> inlineChunkOutcomes{};
    std::vector<SurfaceFlowThermalOutcome> overflowChunkOutcomes;
    std::span<SurfaceFlowThermalOutcome> chunkOutcomes{};
    if (chunkCount <= inlineChunkOutcomeCapacity) {
        chunkOutcomes = std::span<SurfaceFlowThermalOutcome>(inlineChunkOutcomes.data(), chunkCount);
    } else {
        overflowChunkOutcomes.resize(chunkCount);
        chunkOutcomes = overflowChunkOutcomes;
    }
    const auto* edgesData = graph.edges.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    const double* initialEnergiesData = workspace.initialSpecificEnergiesJoulesPerKilogram.data();
    const double* edgeViscousData = workspace.edgeViscousHeatingJoules.data();
    const double* nextVolumesData = workspace.nextMobileVolumesCubicMeters.data();
    const double* nextMassesData = workspace.nextMobileMassesKilograms.data();
    const double* cellAreasData = graph.cellAreasSquareMeters.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkRadiated{};
        world::CompensatedSum chunkSolar{};
        world::CompensatedSum chunkConduction{};
        world::CompensatedSum chunkSolidified{};
        world::CompensatedSum chunkFinalMobileVolume{};
        world::CompensatedSum chunkFinalTotalVolume{};
        world::CompensatedSum chunkFinalTotalMass{};
        world::CompensatedSum chunkFinalTotalThermalEnergy{};

        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            auto& cell = state.cells[cellIndex];
            const double area = cellAreasData[cellIndex];
            const double nextMass = nextMassesData[cellIndex];
            const double nextVolume = nextVolumesData[cellIndex];
            cell.mobileDepthMeters = nextVolume / area;

            if (cell.accretedBedThicknessMeters > 0.0 && !(cell.accretedBedTemperatureKelvin > 0.0)) {
                cell.accretedBedTemperatureKelvin = resolveAccretedBedTemperatureKelvin(cell);
            }

            // Mass-weighted viscous dissipation cell-gather over incident edges (reads only immutable pre-phase state).
            // Weight strictly by positive nextMass so thin wetting fronts below wettingThresholdMeters absorb their
            // full logged viscous heating without dropping ledger energy or leaving temperature stale.
            double cellViscousHeat = 0.0;
            const double selfMass = nextMass > 0.0 ? nextMass : 0.0;
            const std::uint32_t incidenceBegin = offsetsData[cellIndex];
            const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const double viscousHeat = edgeViscousData[edgeIndex];
                if (!(viscousHeat > 0.0)) {
                    continue;
                }
                const auto& edge = edgesData[edgeIndex];
                const std::uint32_t otherCell = edge.firstCellIndex == static_cast<std::uint32_t>(cellIndex)
                                                    ? edge.secondCellIndex
                                                    : edge.firstCellIndex;
                const double otherMass = nextMassesData[otherCell] > 0.0 ? nextMassesData[otherCell] : 0.0;
                const double combinedMass = selfMass + otherMass;
                if (combinedMass > 0.0) {
                    cellViscousHeat += viscousHeat * (selfMass / combinedMass);
                }
            }
            workspace.cellViscousHeatingJoules[cellIndex] = cellViscousHeat;

            if (nextVolume > 0.0 && nextMass > 0.0) {
                const bool unchangedThermalParcel =
                    !advectionSummary.anyPassThroughCell && !(workspace.cellInflowMassesKilograms[cellIndex] > 0.0) &&
                    !(workspace.boundaryVolumeFluxesCubicMeters[cellIndex] > 0.0) && !(cellViscousHeat > 0.0);
                double advectedTemperature = cell.temperatureKelvin;
                double advectedLiquid = cell.liquidMassFraction;
                double advectedSpecificEnergy = initialEnergiesData[cellIndex];
                double advectedAndHeatedEnergy = nextMass * advectedSpecificEnergy;
                if (!unchangedThermalParcel) {
                    cell.densityKilogramsPerCubicMeter = nextMass / nextVolume;
                    advectedAndHeatedEnergy = workspace.nextThermalEnergiesJoules[cellIndex] + cellViscousHeat;
                    advectedSpecificEnergy = advectedAndHeatedEnergy / nextMass;
                    recoverCellTemperatureAndLiquidFractionInline(cell, advectedSpecificEnergy, advectedTemperature,
                                                                  advectedLiquid);
                }
                if (configuration.enableThermalEvolution) {
                    // Solve backward-Euler thermal balance using TRUE nextMass (zero <2.5 cm phantom thermal mass).
                    cell.temperatureKelvin = solveImplicitCellTemperatureKelvin(
                        cell, nextMass, area, stepDurationSeconds, advectedAndHeatedEnergy,
                        configuration.spaceTemperatureKelvin, advectedTemperature);
                    cell.liquidMassFraction = evaluateCellLiquidFractionInline(
                        cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
                    accumulateCellSurfaceThermalFluxes(cell, area * stepDurationSeconds, spaceTemperatureFourth,
                                                       chunkRadiated, chunkSolar, chunkConduction);
                } else {
                    cell.temperatureKelvin = advectedTemperature;
                    cell.liquidMassFraction = advectedLiquid;
                }
            } else if (configuration.enableThermalEvolution &&
                       (configuration.coolDryBedSurface || cell.accretedBedThicknessMeters > 0.0)) {
                const bool hasAccretedBed = cell.accretedBedThicknessMeters > 0.0;
                const double bedStartTemperature =
                    hasAccretedBed ? resolveAccretedBedTemperatureKelvin(cell) : cell.temperatureKelvin;
                const double thermalLayerThickness = hasAccretedBed
                                                         ? cell.accretedBedThicknessMeters
                                                         : (configuration.minimumSurfaceThermalSkinMeters > 0.0
                                                                ? configuration.minimumSurfaceThermalSkinMeters
                                                                : defaultSolidBedThermalSkinMeters);
                const double thermalLayerMass = cell.densityKilogramsPerCubicMeter * thermalLayerThickness * area;
                const double initialLayerEnergy =
                    thermalLayerMass *
                    computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, bedStartTemperature);
                cell.temperatureKelvin = solveImplicitCellTemperatureKelvin(
                    cell, thermalLayerMass, area, stepDurationSeconds, initialLayerEnergy,
                    configuration.spaceTemperatureKelvin, bedStartTemperature);
                cell.liquidMassFraction = evaluateCellLiquidFractionInline(
                    cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
                if (hasAccretedBed) {
                    cell.accretedBedTemperatureKelvin = cell.temperatureKelvin;
                    accumulateCellSurfaceThermalFluxes(cell, area * stepDurationSeconds, spaceTemperatureFourth,
                                                       chunkRadiated, chunkSolar, chunkConduction);
                }
            }

            if (configuration.enablePhaseExchange) {
                double solidifiedVolume = 0.0;
                applyConservativePhaseTransfer(cell, area, stepDurationSeconds, configuration, solidifiedVolume);
                world::accumulate(chunkSolidified, solidifiedVolume);
            }

            const double finalTotalVolume = (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * area;
            world::accumulate(chunkFinalMobileVolume, cell.mobileDepthMeters * area);
            world::accumulate(chunkFinalTotalVolume, finalTotalVolume);
            world::accumulate(chunkFinalTotalMass, finalTotalVolume * cell.densityKilogramsPerCubicMeter);
            double finalCellThermalEnergy = 0.0;
            if (cell.mobileDepthMeters > 0.0) {
                finalCellThermalEnergy +=
                    cell.mobileDepthMeters * area * cell.densityKilogramsPerCubicMeter *
                    computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, cell.temperatureKelvin);
            }
            if (cell.accretedBedThicknessMeters > 0.0) {
                const double finalBedTemperature = resolveAccretedBedTemperatureKelvin(cell);
                finalCellThermalEnergy +=
                    cell.accretedBedThicknessMeters * area * cell.densityKilogramsPerCubicMeter *
                    computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, finalBedTemperature);
            }
            world::accumulate(chunkFinalTotalThermalEnergy, finalCellThermalEnergy);
        }

        chunkOutcomes[chunkIndex] = SurfaceFlowThermalOutcome{
            .radiatedEnergyJoules = world::combined(chunkRadiated),
            .absorbedSolarEnergyJoules = world::combined(chunkSolar),
            .substrateConductionEnergyJoules = world::combined(chunkConduction),
            .netSolidifiedVolumeCubicMeters = world::combined(chunkSolidified),
            .finalTotalThermalEnergyJoules = world::combined(chunkFinalTotalThermalEnergy),
            .finalMobileVolumeCubicMeters = world::combined(chunkFinalMobileVolume),
            .finalTotalVolumeCubicMeters = world::combined(chunkFinalTotalVolume),
            .finalTotalMassKilograms = world::combined(chunkFinalTotalMass),
        };
    });

    world::CompensatedSum totalRadiated{}, totalSolar{}, totalConduction{}, totalSolidified{};
    world::CompensatedSum totalFinalMobileVolume{}, totalFinalTotalVolume{}, totalFinalTotalMass{};
    world::CompensatedSum totalFinalThermalEnergy{};
    for (const auto& outcome : chunkOutcomes) {
        world::accumulate(totalRadiated, outcome.radiatedEnergyJoules);
        world::accumulate(totalSolar, outcome.absorbedSolarEnergyJoules);
        world::accumulate(totalConduction, outcome.substrateConductionEnergyJoules);
        world::accumulate(totalSolidified, outcome.netSolidifiedVolumeCubicMeters);
        world::accumulate(totalFinalMobileVolume, outcome.finalMobileVolumeCubicMeters);
        world::accumulate(totalFinalTotalVolume, outcome.finalTotalVolumeCubicMeters);
        world::accumulate(totalFinalTotalMass, outcome.finalTotalMassKilograms);
        world::accumulate(totalFinalThermalEnergy, outcome.finalTotalThermalEnergyJoules);
    }
    return SurfaceFlowThermalOutcome{
        .radiatedEnergyJoules = world::combined(totalRadiated),
        .absorbedSolarEnergyJoules = world::combined(totalSolar),
        .substrateConductionEnergyJoules = world::combined(totalConduction),
        .netSolidifiedVolumeCubicMeters = world::combined(totalSolidified),
        .boundaryMassFluxKilograms = advectionSummary.boundaryMassFluxKilograms,
        .boundaryThermalEnergyFluxJoules = advectionSummary.boundaryThermalEnergyFluxJoules,
        .initialTotalThermalEnergyJoules = advectionSummary.initialTotalThermalEnergyJoules,
        .finalTotalThermalEnergyJoules = world::combined(totalFinalThermalEnergy),
        .finalMobileVolumeCubicMeters = world::combined(totalFinalMobileVolume),
        .finalTotalVolumeCubicMeters = world::combined(totalFinalTotalVolume),
        .finalTotalMassKilograms = world::combined(totalFinalTotalMass),
    };
}

} // namespace derivean::simulation::surfaceFlow
