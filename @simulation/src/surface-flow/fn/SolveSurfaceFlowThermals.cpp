// Cohesive parallel surface-flow thermal & phase-transfer update (~297 lines): performs deterministic
// cell-gather upwind advection, viscous heating injection, radiative cooling, and conservative freezing/melting.
#include "surface-flow/fn/SolveSurfaceFlowThermals.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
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

    workspace.initialSpecificEnergiesJoulesPerKilogram.resize(cellCount);
    workspace.cellInflowMassesKilograms.resize(cellCount);
    workspace.nextMobileMassesKilograms.resize(cellCount);
    workspace.nextThermalEnergiesJoules.resize(cellCount);
    workspace.cellViscousHeatingJoules.resize(cellCount);
    workspace.chunkPartialSums.resize(chunkCount);

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            workspace.initialSpecificEnergiesJoulesPerKilogram[cellIndex] =
                computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
        }
    });

    // Deterministic parallel cell-gather upwind advection and mass/energy reconstruction (1T == NT bit-exact).
    const auto* edgesData = graph.edges.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    const auto* edgeSignsData = graph.cellEdgeSigns.data();
    const double* edgeFluxesData = workspace.edgeVolumeFluxesCubicMeters.data();
    const double* initialEnergiesData = workspace.initialSpecificEnergiesJoulesPerKilogram.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkBoundaryMass{};
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            auto& cell = state.cells[cellIndex];
            const double area = graph.cellAreasSquareMeters[cellIndex];
            const double initialVolume = cell.mobileDepthMeters * area;
            const double nextVolume = workspace.nextMobileVolumesCubicMeters[cellIndex];
            const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
            const double boundaryInflowVolume = std::max(0.0, boundaryVolume);
            const double boundaryOutflowVolume = std::max(0.0, -boundaryVolume);

            double gatheredOutflowVolume = 0.0;
            double gatheredInflowVolume = 0.0;
            double gatheredInflowMass = 0.0;
            double gatheredInflowEnergy = 0.0;
            const std::uint32_t incidenceBegin = offsetsData[cellIndex];
            const std::uint32_t incidenceEnd = offsetsData[cellIndex + 1U];
            for (std::uint32_t incidence = incidenceBegin; incidence < incidenceEnd; ++incidence) {
                const std::uint32_t edgeIndex = edgeIndicesData[incidence];
                const double signedFlux = static_cast<double>(edgeSignsData[incidence]) * edgeFluxesData[edgeIndex];
                if (signedFlux > 0.0) {
                    gatheredOutflowVolume += signedFlux;
                } else if (signedFlux < 0.0) {
                    const auto& edge = edgesData[edgeIndex];
                    const std::uint32_t donor = edge.firstCellIndex == static_cast<std::uint32_t>(cellIndex)
                                                    ? edge.secondCellIndex
                                                    : edge.firstCellIndex;
                    const double movedVolume = -signedFlux;
                    const double movedMass = state.cells[donor].densityKilogramsPerCubicMeter * movedVolume;
                    gatheredInflowVolume += movedVolume;
                    gatheredInflowMass += movedMass;
                    gatheredInflowEnergy += movedMass * initialEnergiesData[donor];
                }
            }
            workspace.cellInflowMassesKilograms[cellIndex] = gatheredInflowMass;

            const double totalOutflowVolume = gatheredOutflowVolume + boundaryOutflowVolume;
            const double totalInflowVolume = gatheredInflowVolume + boundaryInflowVolume;
            double totalInflowMass = gatheredInflowMass;
            double totalInflowEnergy = gatheredInflowEnergy;
            if (boundaryVolume != 0.0) {
                world::accumulate(chunkBoundaryMass, cell.densityKilogramsPerCubicMeter * boundaryVolume);
            }
            if (boundaryInflowVolume > 0.0) {
                const double inflowMass = cell.densityKilogramsPerCubicMeter * boundaryInflowVolume;
                const double inflowTemperatureKelvin =
                    cell.boundaryTemperatureKelvin > 0.0 ? cell.boundaryTemperatureKelvin : cell.temperatureKelvin;
                totalInflowMass += inflowMass;
                totalInflowEnergy +=
                    inflowMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, inflowTemperatureKelvin);
            }

            if (!(nextVolume > 0.0)) {
                workspace.nextMobileMassesKilograms[cellIndex] = 0.0;
                workspace.nextThermalEnergiesJoules[cellIndex] = 0.0;
            } else if (totalOutflowVolume <= initialVolume) {
                const double remainingVolume = initialVolume - totalOutflowVolume;
                const double remainingMass = cell.densityKilogramsPerCubicMeter * remainingVolume;
                const double remainingEnergy = remainingMass * initialEnergiesData[cellIndex];
                workspace.nextMobileMassesKilograms[cellIndex] = remainingMass + totalInflowMass;
                workspace.nextThermalEnergiesJoules[cellIndex] = remainingEnergy + totalInflowEnergy;
            } else if (totalInflowVolume > 0.0 && totalInflowMass > 0.0) {
                // Pass-through cell (CFL > 1): remaining fluid carries the exact incoming mixture density and energy.
                const double inflowDensity = totalInflowMass / totalInflowVolume;
                const double inflowSpecificEnergy = totalInflowEnergy / totalInflowMass;
                const double nextMass = inflowDensity * nextVolume;
                workspace.nextMobileMassesKilograms[cellIndex] = nextMass;
                workspace.nextThermalEnergiesJoules[cellIndex] = nextMass * inflowSpecificEnergy;
            } else {
                const double nextMass = cell.densityKilogramsPerCubicMeter * nextVolume;
                workspace.nextMobileMassesKilograms[cellIndex] = nextMass;
                workspace.nextThermalEnergiesJoules[cellIndex] = nextMass * initialEnergiesData[cellIndex];
            }
            cell.mobileDepthMeters = nextVolume / area;
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryMass);
    });

    world::CompensatedSum boundaryMassSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(boundaryMassSum, workspace.chunkPartialSums[chunkIndex]);
    }

    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    std::vector<SurfaceFlowThermalOutcome> chunkOutcomes(chunkCount);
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
                const bool unchangedThermalParcel = !(workspace.cellInflowMassesKilograms[cellIndex] > 0.0) &&
                                                    !(workspace.boundaryVolumeFluxesCubicMeters[cellIndex] > 0.0) &&
                                                    !(cellViscousHeat > 0.0);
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
                    const double skinMeters = std::max(0.0, configuration.minimumSurfaceThermalSkinMeters);
                    const double effectiveMass =
                        std::max(nextMass, cell.densityKilogramsPerCubicMeter *
                                               std::max(cell.mobileDepthMeters, skinMeters) * area);
                    const double targetEnergy =
                        effectiveMass > nextMass ? (effectiveMass * advectedSpecificEnergy) : advectedAndHeatedEnergy;
                    cell.temperatureKelvin =
                        solveImplicitCellTemperatureKelvin(cell, effectiveMass, area, stepDurationSeconds, targetEnergy,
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
                const double skinThickness = configuration.minimumSurfaceThermalSkinMeters > 0.0
                                                 ? configuration.minimumSurfaceThermalSkinMeters
                                                 : defaultSolidBedThermalSkinMeters;
                const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
                const double initialSkinEnergy =
                    skinMass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
                cell.temperatureKelvin =
                    solveImplicitCellTemperatureKelvin(cell, skinMass, area, stepDurationSeconds, initialSkinEnergy,
                                                       configuration.spaceTemperatureKelvin, cell.temperatureKelvin);
                cell.liquidMassFraction = evaluateCellLiquidFraction(
                    cell.temperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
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
        .boundaryMassFluxKilograms = world::combined(boundaryMassSum),
        .finalMobileVolumeCubicMeters = world::combined(totalFinalMobileVolume),
        .finalTotalVolumeCubicMeters = world::combined(totalFinalTotalVolume),
        .finalTotalMassKilograms = world::combined(totalFinalTotalMass),
    };
}

} // namespace derivean::simulation::surfaceFlow
