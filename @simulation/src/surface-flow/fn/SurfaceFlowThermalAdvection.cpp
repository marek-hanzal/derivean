#include "surface-flow/fn/SurfaceFlowThermalAdvection.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowDispatch.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::surfaceFlow::detail {

SurfaceFlowAdvectionSummary advectSurfaceFlowMassAndThermalEnergy(const SurfaceFlowGraph& graph,
                                                                  SurfaceFlowState& state,
                                                                  SurfaceFlowWorkspace& workspace,
                                                                  core::WorkQueue* workQueue) {
    const std::size_t cellCount = state.cells.size();
    const std::size_t chunkCount = (cellCount + parallelCellChunkSize - 1U) / parallelCellChunkSize;

    workspace.initialSpecificEnergiesJoulesPerKilogram.resize(cellCount);
    workspace.cellInflowMassesKilograms.resize(cellCount);
    workspace.nextMobileMassesKilograms.resize(cellCount);
    workspace.nextThermalEnergiesJoules.resize(cellCount);
    workspace.cellViscousHeatingJoules.resize(cellCount);
    workspace.advectionDiagonalVolumesCubicMeters.resize(cellCount);
    workspace.chunkPartialSums.resize(chunkCount);
    workspace.chunkSecondaryPartialSums.resize(chunkCount);
    workspace.chunkTertiaryPartialSums.resize(chunkCount);
    workspace.chunkFlags.resize(chunkCount);
    workspace.chunkMaximumValues.resize(chunkCount);

    const bool reusePreparedInitialThermals = workspace.hasPreparedInitialCellThermals &&
                                              workspace.initialSpecificEnergiesJoulesPerKilogram.size() == cellCount;
    workspace.hasPreparedInitialCellThermals = false;
    double initialTotalThermalEnergy = workspace.initialTotalThermalEnergyJoules;
    if (!reusePreparedInitialThermals) {
        dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * parallelCellChunkSize;
            const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
            world::CompensatedSum chunkInitialEnergy{};
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                const auto& cell = state.cells[cellIndex];
                const double specificEnergy =
                    computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, cell.temperatureKelvin);
                workspace.initialSpecificEnergiesJoulesPerKilogram[cellIndex] = specificEnergy;
                const double area = graph.cellAreasSquareMeters[cellIndex];
                double cellThermalEnergy = 0.0;
                if (cell.mobileDepthMeters > 0.0) {
                    cellThermalEnergy +=
                        cell.mobileDepthMeters * area * cell.densityKilogramsPerCubicMeter * specificEnergy;
                }
                if (cell.accretedBedThicknessMeters > 0.0) {
                    const double bedTemperatureKelvin = resolveAccretedBedTemperatureKelvin(cell);
                    cellThermalEnergy +=
                        cell.accretedBedThicknessMeters * area * cell.densityKilogramsPerCubicMeter *
                        computeCellSpecificInternalEnergyJoulesPerKilogramInline(cell, bedTemperatureKelvin);
                }
                world::accumulate(chunkInitialEnergy, cellThermalEnergy);
            }
            workspace.chunkTertiaryPartialSums[chunkIndex] = world::combined(chunkInitialEnergy);
        });
        world::CompensatedSum initialEnergySum{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(initialEnergySum, workspace.chunkTertiaryPartialSums[chunkIndex]);
        }
        initialTotalThermalEnergy = world::combined(initialEnergySum);
    }

    // Deterministic parallel cell-gather upwind advection and mass/energy reconstruction reading donor densities from
    // 64B-aligned cellStructureOfArrays to eliminate 200B AoS random cache misses (1T == NT bit-exact).
    const bool useCellStructureOfArrays =
        workspace.cellStructureOfArrays.valid &&
        workspace.cellStructureOfArrays.densityKilogramsPerCubicMeter.size() == cellCount;
    const double* cachedMobileDepths =
        useCellStructureOfArrays ? workspace.cellStructureOfArrays.mobileDepthMeters.data() : nullptr;
    const double* cachedDensities =
        useCellStructureOfArrays ? workspace.cellStructureOfArrays.densityKilogramsPerCubicMeter.data() : nullptr;
    const double* cellAreasData = graph.cellAreasSquareMeters.data();
    const auto* edgesData = graph.edges.data();
    const auto* offsetsData = graph.cellEdgeOffsets.data();
    const auto* edgeIndicesData = graph.cellEdgeIndices.data();
    const auto* edgeSignsData = graph.cellEdgeSigns.data();
    const double* edgeFluxesData = workspace.edgeVolumeFluxesCubicMeters.data();
    const double* initialEnergiesData = workspace.initialSpecificEnergiesJoulesPerKilogram.data();
    const double* nextVolumesData = workspace.nextMobileVolumesCubicMeters.data();
    const double* boundaryVolumesData = workspace.boundaryVolumeFluxesCubicMeters.data();

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        world::CompensatedSum chunkBoundaryMass{};
        world::CompensatedSum chunkBoundaryEnergy{};
        bool chunkHasPassThrough = false;
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const double area = cellAreasData[cellIndex];
            const double mobileDepth =
                useCellStructureOfArrays ? cachedMobileDepths[cellIndex] : state.cells[cellIndex].mobileDepthMeters;
            const double cellDensity = useCellStructureOfArrays ? cachedDensities[cellIndex]
                                                                : state.cells[cellIndex].densityKilogramsPerCubicMeter;
            const double initialVolume = mobileDepth * area;
            const double nextVolume = nextVolumesData[cellIndex];
            const double boundaryVolume = boundaryVolumesData[cellIndex];
            const double boundaryInflowVolume = std::max(0.0, boundaryVolume);
            const double boundaryOutflowVolume = std::max(0.0, -boundaryVolume);

            double gatheredOutflowVolume = 0.0;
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
                    const double donorDensity = useCellStructureOfArrays
                                                    ? cachedDensities[donor]
                                                    : state.cells[donor].densityKilogramsPerCubicMeter;
                    const double movedMass = donorDensity * movedVolume;
                    gatheredInflowMass += movedMass;
                    gatheredInflowEnergy += movedMass * initialEnergiesData[donor];
                }
            }
            workspace.cellInflowMassesKilograms[cellIndex] = gatheredInflowMass;

            const double totalOutflowVolume = gatheredOutflowVolume + boundaryOutflowVolume;
            workspace.advectionDiagonalVolumesCubicMeters[cellIndex] = nextVolume + totalOutflowVolume;
            if (totalOutflowVolume > initialVolume + 1.0e-12 * std::max(initialVolume, 1.0)) {
                chunkHasPassThrough = true;
            }

            double totalInflowMass = gatheredInflowMass;
            double totalInflowEnergy = gatheredInflowEnergy;
            if (boundaryVolume != 0.0) {
                world::accumulate(chunkBoundaryMass, cellDensity * boundaryVolume);
            }
            if (boundaryInflowVolume > 0.0) {
                const auto& cell = state.cells[cellIndex];
                const double inflowMass = cellDensity * boundaryInflowVolume;
                const double inflowTemperatureKelvin =
                    cell.boundaryTemperatureKelvin > 0.0 ? cell.boundaryTemperatureKelvin : cell.temperatureKelvin;
                const double inflowEnergy = inflowMass * computeCellSpecificInternalEnergyJoulesPerKilogramInline(
                                                             cell, inflowTemperatureKelvin);
                totalInflowMass += inflowMass;
                totalInflowEnergy += inflowEnergy;
                world::accumulate(chunkBoundaryEnergy, inflowEnergy);
            } else if (boundaryOutflowVolume > 0.0) {
                world::accumulate(chunkBoundaryEnergy,
                                  -cellDensity * boundaryOutflowVolume * initialEnergiesData[cellIndex]);
            }

            if (!(nextVolume > 0.0)) {
                workspace.nextMobileMassesKilograms[cellIndex] = 0.0;
                workspace.nextThermalEnergiesJoules[cellIndex] = 0.0;
            } else {
                const double remainingVolume = std::max(0.0, initialVolume - totalOutflowVolume);
                const double remainingMass = cellDensity * remainingVolume;
                const double remainingEnergy = remainingMass * initialEnergiesData[cellIndex];
                workspace.nextMobileMassesKilograms[cellIndex] = remainingMass + totalInflowMass;
                workspace.nextThermalEnergiesJoules[cellIndex] = remainingEnergy + totalInflowEnergy;
            }
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryMass);
        workspace.chunkSecondaryPartialSums[chunkIndex] = world::combined(chunkBoundaryEnergy);
        workspace.chunkFlags[chunkIndex] = chunkHasPassThrough ? 1U : 0U;
    });

    const bool anyPassThroughCell = std::ranges::any_of(workspace.chunkFlags, [](std::uint8_t flag) noexcept {
        return flag != 0U;
    });

    if (anyPassThroughCell) {
        solveImplicitPassThroughAdvection(graph, state, workspace, workQueue);
    }

    world::CompensatedSum boundaryMassSum{};
    world::CompensatedSum boundaryEnergySum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(boundaryMassSum, workspace.chunkPartialSums[chunkIndex]);
        world::accumulate(boundaryEnergySum, workspace.chunkSecondaryPartialSums[chunkIndex]);
    }
    return SurfaceFlowAdvectionSummary{
        .anyPassThroughCell = anyPassThroughCell,
        .boundaryMassFluxKilograms = world::combined(boundaryMassSum),
        .boundaryThermalEnergyFluxJoules = world::combined(boundaryEnergySum),
        .initialTotalThermalEnergyJoules = initialTotalThermalEnergy,
    };
}

} // namespace derivean::simulation::surfaceFlow::detail
