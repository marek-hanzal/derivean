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
    workspace.chunkFlags.resize(chunkCount);
    workspace.chunkMaximumValues.resize(chunkCount);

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
        bool chunkHasPassThrough = false;
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            const auto& cell = state.cells[cellIndex];
            const double area = graph.cellAreasSquareMeters[cellIndex];
            const double initialVolume = cell.mobileDepthMeters * area;
            const double nextVolume = workspace.nextMobileVolumesCubicMeters[cellIndex];
            const double boundaryVolume = workspace.boundaryVolumeFluxesCubicMeters[cellIndex];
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
                    const double movedMass = state.cells[donor].densityKilogramsPerCubicMeter * movedVolume;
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
            } else {
                const double remainingVolume = std::max(0.0, initialVolume - totalOutflowVolume);
                const double remainingMass = cell.densityKilogramsPerCubicMeter * remainingVolume;
                const double remainingEnergy = remainingMass * initialEnergiesData[cellIndex];
                workspace.nextMobileMassesKilograms[cellIndex] = remainingMass + totalInflowMass;
                workspace.nextThermalEnergiesJoules[cellIndex] = remainingEnergy + totalInflowEnergy;
            }
        }
        workspace.chunkPartialSums[chunkIndex] = world::combined(chunkBoundaryMass);
        workspace.chunkFlags[chunkIndex] = chunkHasPassThrough ? 1U : 0U;
    });

    const bool anyPassThroughCell = std::ranges::any_of(workspace.chunkFlags, [](std::uint8_t flag) noexcept {
        return flag != 0U;
    });

    // When any cell has CFL > 1 (totalOutflowVolume > initialVolume), solve the exact conservative implicit upwind
    // M-matrix system D_i * q_i - sum_{j->i} F_e * q_j = V_i^0 * q_i^0 + V_bnd,in * q_bnd,in for both mass density
    // rho_i and internal energy density (rho * u)_i.
    if (anyPassThroughCell) {
        solveImplicitPassThroughAdvection(graph, state, workspace, workQueue);
    }

    dispatchSurfaceFlowChunks(cellCount, parallelCellChunkSize, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * parallelCellChunkSize;
        const std::size_t end = std::min(begin + parallelCellChunkSize, cellCount);
        for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            state.cells[cellIndex].mobileDepthMeters =
                workspace.nextMobileVolumesCubicMeters[cellIndex] / graph.cellAreasSquareMeters[cellIndex];
        }
    });

    world::CompensatedSum boundaryMassSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(boundaryMassSum, workspace.chunkPartialSums[chunkIndex]);
    }
    return SurfaceFlowAdvectionSummary{
        .anyPassThroughCell = anyPassThroughCell,
        .boundaryMassFluxKilograms = world::combined(boundaryMassSum),
    };
}

} // namespace derivean::simulation::surfaceFlow::detail
