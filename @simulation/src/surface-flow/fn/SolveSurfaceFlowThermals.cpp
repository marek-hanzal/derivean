#include "surface-flow/fn/SolveSurfaceFlowThermals.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"
#include "surface-flow/fn/SurfaceFlowThermalAdvection.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::surfaceFlow {
namespace {

[[nodiscard]] double fourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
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
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    std::vector<SurfaceFlowThermalOutcome> chunkOutcomes(chunkCount);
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

        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            auto& cell = state.cells[cellIndex];
            const double area = cellAreasData[cellIndex];
            const double nextMass = nextMassesData[cellIndex];
            const double nextVolume = nextVolumesData[cellIndex];

            // Mass-weighted viscous dissipation cell-gather over incident edges (reads only immutable pre-phase state).
            double cellViscousHeat = 0.0;
            const double selfMass = (nextVolume / area) > configuration.wettingThresholdMeters ? nextMass : 0.0;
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
                const double otherMass =
                    (nextVolumesData[otherCell] / cellAreasData[otherCell]) > configuration.wettingThresholdMeters
                        ? nextMassesData[otherCell]
                        : 0.0;
                const double combinedMass = selfMass + otherMass;
                if (combinedMass > 0.0) {
                    cellViscousHeat += viscousHeat * (selfMass / combinedMass);
                }
            }
            workspace.cellViscousHeatingJoules[cellIndex] = cellViscousHeat;

            if (cell.mobileDepthMeters > configuration.wettingThresholdMeters && nextMass > 0.0) {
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
                    recoverCellTemperatureAndLiquidFraction(cell, advectedSpecificEnergy, advectedTemperature,
                                                            advectedLiquid);
                }
                if (configuration.enableThermalEvolution) {
                    // Solve backward-Euler thermal balance using TRUE nextMass (zero <2.5 cm phantom thermal mass).
                    cell.temperatureKelvin = solveImplicitCellTemperatureKelvin(
                        cell, nextMass, area, stepDurationSeconds, advectedAndHeatedEnergy,
                        configuration.spaceTemperatureKelvin, advectedTemperature);
                    cell.liquidMassFraction = evaluateCellLiquidFraction(
                        cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
                    const double areaStep = area * stepDurationSeconds;
                    world::accumulate(chunkRadiated,
                                      std::max(0.0, cell.surfaceEmissivity) * stefanBoltzmann *
                                          (fourthPower(cell.temperatureKelvin) - spaceTemperatureFourth) * areaStep);
                    world::accumulate(chunkSolar, (1.0 - std::clamp(cell.surfaceAlbedo, 0.0, 1.0)) *
                                                      std::max(0.0, cell.solarIrradianceWattsPerSquareMeter) *
                                                      areaStep);
                    world::accumulate(chunkConduction,
                                      std::max(0.0, cell.substrateConductanceWattsPerSquareMeterKelvin) *
                                          (cell.substrateTemperatureKelvin - cell.temperatureKelvin) * areaStep);
                } else {
                    cell.temperatureKelvin = advectedTemperature;
                    cell.liquidMassFraction = advectedLiquid;
                }
            } else if (configuration.enableThermalEvolution &&
                       (configuration.coolDryBedSurface || cell.accretedBedThicknessMeters > 0.0)) {
                const double bedStartTemperature =
                    (cell.accretedBedThicknessMeters > 0.0 && cell.accretedBedTemperatureKelvin > 0.0)
                        ? cell.accretedBedTemperatureKelvin
                        : cell.temperatureKelvin;
                const double thermalLayerThickness = cell.accretedBedThicknessMeters > 0.0
                                                         ? cell.accretedBedThicknessMeters
                                                         : (configuration.minimumSurfaceThermalSkinMeters > 0.0
                                                                ? configuration.minimumSurfaceThermalSkinMeters
                                                                : defaultSolidBedThermalSkinMeters);
                const double thermalLayerMass = cell.densityKilogramsPerCubicMeter * thermalLayerThickness * area;
                const double initialLayerEnergy =
                    thermalLayerMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, bedStartTemperature);
                cell.temperatureKelvin = solveImplicitCellTemperatureKelvin(
                    cell, thermalLayerMass, area, stepDurationSeconds, initialLayerEnergy,
                    configuration.spaceTemperatureKelvin, bedStartTemperature);
                cell.liquidMassFraction = evaluateCellLiquidFraction(
                    cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
                if (cell.accretedBedThicknessMeters > 0.0) {
                    cell.accretedBedTemperatureKelvin = cell.temperatureKelvin;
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
        }

        chunkOutcomes[chunkIndex] = SurfaceFlowThermalOutcome{
            .radiatedEnergyJoules = world::combined(chunkRadiated),
            .absorbedSolarEnergyJoules = world::combined(chunkSolar),
            .substrateConductionEnergyJoules = world::combined(chunkConduction),
            .netSolidifiedVolumeCubicMeters = world::combined(chunkSolidified),
            .finalMobileVolumeCubicMeters = world::combined(chunkFinalMobileVolume),
            .finalTotalVolumeCubicMeters = world::combined(chunkFinalTotalVolume),
            .finalTotalMassKilograms = world::combined(chunkFinalTotalMass),
        };
    });

    world::CompensatedSum totalRadiated{}, totalSolar{}, totalConduction{}, totalSolidified{};
    world::CompensatedSum totalFinalMobileVolume{}, totalFinalTotalVolume{}, totalFinalTotalMass{};
    for (const auto& outcome : chunkOutcomes) {
        world::accumulate(totalRadiated, outcome.radiatedEnergyJoules);
        world::accumulate(totalSolar, outcome.absorbedSolarEnergyJoules);
        world::accumulate(totalConduction, outcome.substrateConductionEnergyJoules);
        world::accumulate(totalSolidified, outcome.netSolidifiedVolumeCubicMeters);
        world::accumulate(totalFinalMobileVolume, outcome.finalMobileVolumeCubicMeters);
        world::accumulate(totalFinalTotalVolume, outcome.finalTotalVolumeCubicMeters);
        world::accumulate(totalFinalTotalMass, outcome.finalTotalMassKilograms);
    }
    return SurfaceFlowThermalOutcome{
        .radiatedEnergyJoules = world::combined(totalRadiated),
        .absorbedSolarEnergyJoules = world::combined(totalSolar),
        .substrateConductionEnergyJoules = world::combined(totalConduction),
        .netSolidifiedVolumeCubicMeters = world::combined(totalSolidified),
        .boundaryMassFluxKilograms = advectionSummary.boundaryMassFluxKilograms,
        .finalMobileVolumeCubicMeters = world::combined(totalFinalMobileVolume),
        .finalTotalVolumeCubicMeters = world::combined(totalFinalTotalVolume),
        .finalTotalMassKilograms = world::combined(totalFinalTotalMass),
    };
}

} // namespace derivean::simulation::surfaceFlow
