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
    const std::size_t edgeCount = graph.edges.size();

    workspace.initialSpecificEnergiesJoulesPerKilogram.resize(cellCount);
    workspace.cellInflowVolumesCubicMeters.assign(cellCount, 0.0);
    workspace.cellInflowMassesKilograms.assign(cellCount, 0.0);
    workspace.cellInflowEnergiesJoules.assign(cellCount, 0.0);
    workspace.cellOutflowVolumesCubicMeters.assign(cellCount, 0.0);
    workspace.nextMobileMassesKilograms.resize(cellCount);
    workspace.nextThermalEnergiesJoules.resize(cellCount);
    workspace.cellViscousHeatingJoules.assign(cellCount, 0.0);

    auto& inflowVolumes = workspace.cellInflowVolumesCubicMeters;
    auto& inflowMasses = workspace.cellInflowMassesKilograms;
    auto& inflowEnergies = workspace.cellInflowEnergiesJoules;
    auto& outflowVolumes = workspace.cellOutflowVolumesCubicMeters;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        workspace.initialSpecificEnergiesJoulesPerKilogram[cellIndex] =
            computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
    }

    // Accumulate exact paired upwind inflows and outflows separately (zero intermediate clamping).
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = graph.edges[edgeIndex];
        const double volumeFlux = workspace.edgeVolumeFluxesCubicMeters[edgeIndex];
        if (volumeFlux == 0.0) {
            continue;
        }
        const std::uint32_t donor = volumeFlux > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
        const std::uint32_t receiver = volumeFlux > 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
        const double movedVolume = std::abs(volumeFlux);
        const double movedMass = state.cells[donor].densityKilogramsPerCubicMeter * movedVolume;
        const double movedEnergy = movedMass * workspace.initialSpecificEnergiesJoulesPerKilogram[donor];
        outflowVolumes[donor] += movedVolume;
        inflowVolumes[receiver] += movedVolume;
        inflowMasses[receiver] += movedMass;
        inflowEnergies[receiver] += movedEnergy;
    }

    // Reconstruct discrete-maximum-principle-preserving cell mass and thermal energy after advection + boundaries.
    world::CompensatedSum boundaryMassSum{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = state.cells[cellIndex];
        const double area = graph.cellAreasSquareMeters[cellIndex];
        const double initialVolume = cell.mobileDepthMeters * area;
        const double nextVolume = workspace.nextMobileVolumesCubicMeters[cellIndex];
        const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
        const double boundaryInflowVolume = std::max(0.0, boundaryVolume);
        const double boundaryOutflowVolume = std::max(0.0, -boundaryVolume);
        const double totalOutflowVolume = outflowVolumes[cellIndex] + boundaryOutflowVolume;
        const double totalInflowVolume = inflowVolumes[cellIndex] + boundaryInflowVolume;

        double totalInflowMass = inflowMasses[cellIndex];
        double totalInflowEnergy = inflowEnergies[cellIndex];
        if (boundaryVolume != 0.0) {
            world::accumulate(boundaryMassSum, cell.densityKilogramsPerCubicMeter * boundaryVolume);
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
            const double remainingEnergy =
                remainingMass * workspace.initialSpecificEnergiesJoulesPerKilogram[cellIndex];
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
            workspace.nextThermalEnergiesJoules[cellIndex] =
                nextMass * workspace.initialSpecificEnergiesJoulesPerKilogram[cellIndex];
        }
        cell.mobileDepthMeters = nextVolume / area;
    }

    // Mass-weighted viscous dissipation deposition (exact energy conservation with zero thin-film thermal spikes).
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const double viscousHeat = workspace.edgeViscousHeatingJoules[edgeIndex];
        if (!(viscousHeat > 0.0)) {
            continue;
        }
        const auto& edge = graph.edges[edgeIndex];
        const double firstMass =
            state.cells[edge.firstCellIndex].mobileDepthMeters > configuration.wettingThresholdMeters
                ? workspace.nextMobileMassesKilograms[edge.firstCellIndex]
                : 0.0;
        const double secondMass =
            state.cells[edge.secondCellIndex].mobileDepthMeters > configuration.wettingThresholdMeters
                ? workspace.nextMobileMassesKilograms[edge.secondCellIndex]
                : 0.0;
        const double combinedMass = firstMass + secondMass;
        if (combinedMass > 0.0) {
            workspace.cellViscousHeatingJoules[edge.firstCellIndex] += viscousHeat * (firstMass / combinedMass);
            workspace.cellViscousHeatingJoules[edge.secondCellIndex] += viscousHeat * (secondMass / combinedMass);
        }
    }

    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;
    const double spaceTemperatureFourth = fourthPower(configuration.spaceTemperatureKelvin);
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    std::vector<SurfaceFlowThermalOutcome> chunkOutcomes(chunkCount);

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkRadiated{};
        world::CompensatedSum chunkSolar{};
        world::CompensatedSum chunkConduction{};
        world::CompensatedSum chunkSolidified{};

        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            auto& cell = state.cells[cellIndex];
            const double area = graph.cellAreasSquareMeters[cellIndex];
            const double nextMass = workspace.nextMobileMassesKilograms[cellIndex];
            const double nextVolume = workspace.nextMobileVolumesCubicMeters[cellIndex];

            if (cell.mobileDepthMeters > configuration.wettingThresholdMeters && nextMass > 0.0) {
                const bool unchangedThermalParcel = !(inflowMasses[cellIndex] > 0.0) &&
                                                    !(workspace.boundaryVolumeFluxesCubicMeters[cellIndex] > 0.0) &&
                                                    !(workspace.cellViscousHeatingJoules[cellIndex] > 0.0);
                double advectedTemperature = cell.temperatureKelvin;
                double advectedLiquid = cell.liquidMassFraction;
                double advectedSpecificEnergy = workspace.initialSpecificEnergiesJoulesPerKilogram[cellIndex];
                double advectedAndHeatedEnergy = nextMass * advectedSpecificEnergy;
                if (!unchangedThermalParcel) {
                    cell.densityKilogramsPerCubicMeter = nextMass / nextVolume;
                    advectedAndHeatedEnergy =
                        workspace.nextThermalEnergiesJoules[cellIndex] + workspace.cellViscousHeatingJoules[cellIndex];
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
        }

        chunkOutcomes[chunkIndex] = SurfaceFlowThermalOutcome{
            .radiatedEnergyJoules = world::combined(chunkRadiated),
            .absorbedSolarEnergyJoules = world::combined(chunkSolar),
            .substrateConductionEnergyJoules = world::combined(chunkConduction),
            .netSolidifiedVolumeCubicMeters = world::combined(chunkSolidified),
        };
    });

    world::CompensatedSum totalRadiated{}, totalSolar{}, totalConduction{}, totalSolidified{};
    for (const auto& outcome : chunkOutcomes) {
        world::accumulate(totalRadiated, outcome.radiatedEnergyJoules);
        world::accumulate(totalSolar, outcome.absorbedSolarEnergyJoules);
        world::accumulate(totalConduction, outcome.substrateConductionEnergyJoules);
        world::accumulate(totalSolidified, outcome.netSolidifiedVolumeCubicMeters);
    }
    return {world::combined(totalRadiated), world::combined(totalSolar), world::combined(totalConduction),
            world::combined(totalSolidified), world::combined(boundaryMassSum)};
}

} // namespace derivean::simulation::surfaceFlow
