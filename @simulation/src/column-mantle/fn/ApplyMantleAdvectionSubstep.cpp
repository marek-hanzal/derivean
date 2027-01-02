// Cohesive conservative mantle advection and overturning substep commit supporting both full-planet and Osher &
// Sanders (1983) two-level active-set local time-stepping (302 lines).
#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"

#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/fn/SoftwarePrefetch.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnMantle::detail {
namespace {

struct MantleActiveDispatchView {
    std::uint32_t cellCount = 0U;
    std::size_t itemCellCount = 0U;
    std::size_t itemEdgeCount = 0U;
    std::size_t dispatchCellChunkSize = 0U;
    std::size_t dispatchEdgeChunkSize = 0U;
    std::size_t dispatchCellChunkCount = 0U;
    const std::uint32_t* activeCellsPointer = nullptr;
    const std::uint32_t* activeEdgesPointer = nullptr;
    const std::uint8_t* activeEdgeFlagsPointer = nullptr;
};

[[nodiscard]] MantleActiveDispatchView buildMantleActiveDispatchView(const planetColumns::PlanetColumns& columns,
                                                                     const MantleAdvectionContext& context,
                                                                     const MantleTransportWorkspace& workspace,
                                                                     bool activeSubsetOnly) noexcept {
    const std::uint32_t cellCount = columns.columnCount();
    return MantleActiveDispatchView{
        .cellCount = cellCount,
        .itemCellCount =
            activeSubsetOnly ? workspace.activeAndHaloCellIndices.size() : static_cast<std::size_t>(cellCount),
        .itemEdgeCount = activeSubsetOnly ? workspace.activeEdgeIndices.size() : columns.edgeCount(),
        .dispatchCellChunkSize = activeSubsetOnly ? context.activeCellChunkSize : context.cellChunkSize,
        .dispatchEdgeChunkSize = activeSubsetOnly ? context.activeEdgeChunkSize : context.edgeChunkSize,
        .dispatchCellChunkCount = activeSubsetOnly ? context.activeCellChunkCount : context.cellChunkCount,
        .activeCellsPointer = activeSubsetOnly ? workspace.activeAndHaloCellIndices.data() : nullptr,
        .activeEdgesPointer = activeSubsetOnly ? workspace.activeEdgeIndices.data() : nullptr,
        .activeEdgeFlagsPointer = activeSubsetOnly ? workspace.edgeIsActiveFlags.data() : nullptr,
    };
}

} // namespace

void commitPositivityLimitedAntisymmetricEdgeEnergyFluxes(planetColumns::PlanetColumns& columns,
                                                          const MantleAdvectionContext& context,
                                                          MantleTransportWorkspace& workspace,
                                                          core::WorkQueue* workQueue, bool activeSubsetOnly) {
    const auto& grid = *columns.grid;
    const MantleActiveDispatchView dispatchView =
        buildMantleActiveDispatchView(columns, context, workspace, activeSubsetOnly);
    if (dispatchView.itemCellCount == 0U || dispatchView.itemEdgeCount == 0U) {
        return;
    }

    workspace.cellEnergyDeltaJoules.resize(dispatchView.cellCount);
    workspace.cellEnergyPositivityScale.resize(dispatchView.cellCount);
    workspace.chunkNeedsPositivityLimiting.assign(dispatchView.dispatchCellChunkCount, 0U);
    planetColumns::dispatchDeterministicChunks(
        dispatchView.itemCellCount, dispatchView.dispatchCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localNeedsLimiting = 0U;
            for (std::size_t itemPosition = beginIndex; itemPosition < endIndex; ++itemPosition) {
                const std::size_t cellIndex =
                    activeSubsetOnly ? static_cast<std::size_t>(dispatchView.activeCellsPointer[itemPosition])
                                     : itemPosition;
                const double energyDelta =
                    activeSubsetOnly
                        ? gatherAntisymmetricActiveCellEnergyDelta(grid, workspace.edgeEnergyFluxJoules,
                                                                   dispatchView.activeEdgeFlagsPointer, cellIndex)
                        : gatherAntisymmetricCellEnergyDelta(grid, workspace.edgeEnergyFluxJoules, cellIndex);
                workspace.cellEnergyDeltaJoules[cellIndex] = energyDelta;
                if (energyDelta < 0.0) {
                    const double maximumRemovableEnergy =
                        std::max(0.0, 0.90 * columns.mantleInternalEnergyJoules[cellIndex]);
                    if (-energyDelta > maximumRemovableEnergy) {
                        localNeedsLimiting = 1U;
                    }
                }
            }
            workspace.chunkNeedsPositivityLimiting[chunkIndex] = localNeedsLimiting;
        });

    bool needsPositivityLimiting = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < dispatchView.dispatchCellChunkCount; ++chunkIndex) {
        if (workspace.chunkNeedsPositivityLimiting[chunkIndex] != 0U) {
            needsPositivityLimiting = true;
            break;
        }
    }

    if (needsPositivityLimiting) {
        // Bound each cell's scale against its GROSS outgoing edge energy so reducing an upstream donor's flux can never
        // drive a downstream cell negative (guarantees E_i' >= 0.10 * E_i >= 0 on any graph with exact conservation).
        planetColumns::dispatchDeterministicChunks(
            dispatchView.itemCellCount, dispatchView.dispatchCellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t itemPosition = beginIndex; itemPosition < endIndex; ++itemPosition) {
                    const std::size_t cellIndex =
                        activeSubsetOnly ? static_cast<std::size_t>(dispatchView.activeCellsPointer[itemPosition])
                                         : itemPosition;
                    double grossOutgoingEnergy = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        if (activeSubsetOnly && dispatchView.activeEdgeFlagsPointer[edgeIndex] == 0U) {
                            continue;
                        }
                        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                        const double signedOutflow = sign * workspace.edgeEnergyFluxJoules[edgeIndex];
                        if (signedOutflow > 0.0) {
                            grossOutgoingEnergy += signedOutflow;
                        }
                    }
                    const double maximumRemovableEnergy =
                        std::max(0.0, 0.90 * columns.mantleInternalEnergyJoules[cellIndex]);
                    workspace.cellEnergyPositivityScale[cellIndex] =
                        (grossOutgoingEnergy > maximumRemovableEnergy) ? (maximumRemovableEnergy / grossOutgoingEnergy)
                                                                       : 1.0;
                }
            });

        planetColumns::dispatchDeterministicChunks(
            dispatchView.itemEdgeCount, dispatchView.dispatchEdgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t itemPosition = beginEdge; itemPosition < endEdge; ++itemPosition) {
                    const std::size_t edgeIndex =
                        activeSubsetOnly ? static_cast<std::size_t>(dispatchView.activeEdgesPointer[itemPosition])
                                         : itemPosition;
                    const auto& edge = grid.edges[edgeIndex];
                    const double flux = workspace.edgeEnergyFluxJoules[edgeIndex];
                    const std::uint32_t losingCell = (flux >= 0.0) ? edge.firstCellIndex : edge.secondCellIndex;
                    workspace.edgeEnergyFluxJoules[edgeIndex] = flux * workspace.cellEnergyPositivityScale[losingCell];
                }
            });
    }

    planetColumns::dispatchDeterministicChunks(
        dispatchView.itemCellCount, dispatchView.dispatchCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t itemPosition = beginIndex; itemPosition < endIndex; ++itemPosition) {
                const std::size_t cellIndex =
                    activeSubsetOnly ? static_cast<std::size_t>(dispatchView.activeCellsPointer[itemPosition])
                                     : itemPosition;
                const double energyDelta =
                    needsPositivityLimiting
                        ? (activeSubsetOnly
                               ? gatherAntisymmetricActiveCellEnergyDelta(grid, workspace.edgeEnergyFluxJoules,
                                                                          dispatchView.activeEdgeFlagsPointer,
                                                                          cellIndex)
                               : gatherAntisymmetricCellEnergyDelta(grid, workspace.edgeEnergyFluxJoules, cellIndex))
                        : workspace.cellEnergyDeltaJoules[cellIndex];
                const double updatedEnergy = columns.mantleInternalEnergyJoules[cellIndex] + energyDelta;
                columns.mantleInternalEnergyJoules[cellIndex] = updatedEnergy;
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                workspace.specificEnthalpyJoulesPerKilogram[cellIndex] =
                    mantleMass > 0.0 ? (updatedEnergy / mantleMass) : 0.0;
            }
        });
}

void applyMantleAdvectionAndOverturningSubstep(planetColumns::PlanetColumns& columns,
                                               const MantleAdvectionContext& context,
                                               MantleTransportWorkspace& workspace, core::WorkQueue* workQueue,
                                               bool activeSubsetOnly) {
    const auto& grid = *columns.grid;
    const MantleActiveDispatchView dispatchView =
        buildMantleActiveDispatchView(columns, context, workspace, activeSubsetOnly);
    if (dispatchView.itemCellCount == 0U || dispatchView.itemEdgeCount == 0U) {
        return;
    }

    const double meanSpecificEnthalpy = context.meanSpecificEnthalpyJoulesPerKilogram;
    const double upwellingDeltaEnthalpy = context.upwellingDeltaSpecificEnthalpyJoulesPerKilogram;
    const double downwellingHardFloorEnthalpy = context.downwellingHardFloorSpecificEnthalpyJoulesPerKilogram;
    const double downwellingSoftFloorEnthalpy = context.downwellingSoftFloorSpecificEnthalpyJoulesPerKilogram;
    const bool hasSuperadiabaticOverturning = (upwellingDeltaEnthalpy > 0.0);
    const bool hasDownwellingFloor = (downwellingSoftFloorEnthalpy > downwellingHardFloorEnthalpy);
    const bool hasInsulatingLidFactor = (workspace.cellInsulatingLidBlanketingFactor.size() == dispatchView.cellCount);

    // Strictly local antisymmetric 2-layer edge energy flux (zero global Robin-Hood correction, exact 0.0 J on
    // inactive antipodes; preserves exact pairwise antisymmetry across fine/halo/coarse local time-stepping
    // interfaces).
    if (hasDownwellingFloor) {
        workspace.cellOverturningCoolingScale.resize(dispatchView.cellCount);
        const auto* edgesData = grid.edges.data();
        constexpr std::size_t edgeGatherPrefetchLookahead = 6U;
        planetColumns::dispatchDeterministicChunks(
            dispatchView.itemCellCount, dispatchView.dispatchCellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t itemPosition = beginIndex; itemPosition < endIndex; ++itemPosition) {
                    const std::size_t cellIndex =
                        activeSubsetOnly ? static_cast<std::size_t>(dispatchView.activeCellsPointer[itemPosition])
                                         : itemPosition;
                    if (!activeSubsetOnly) {
                        scratchMemory::prefetchIndexedRowLookaheadLowLocality(
                            grid.cellIncidentEdgeIndices, grid.cellPolygonVertexCounts, cellIndex, endIndex,
                            edgeGatherPrefetchLookahead, edgesData);
                    }
                    const double currentEnthalpy = workspace.specificEnthalpyJoulesPerKilogram[cellIndex];
                    const double coldDownwellingHeadroom = math::evaluateSmoothStep(
                        downwellingHardFloorEnthalpy, downwellingSoftFloorEnthalpy, currentEnthalpy);
                    if (!(coldDownwellingHeadroom > 0.0)) {
                        workspace.cellOverturningCoolingScale[cellIndex] = 0.0;
                        continue;
                    }
                    const double openSurfaceOverturningTransmission =
                        hasInsulatingLidFactor ? (1.0 - workspace.cellInsulatingLidBlanketingFactor[cellIndex]) : 1.0;
                    double rawDownwellingCoolingEnergy = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        if (activeSubsetOnly && dispatchView.activeEdgeFlagsPointer[edgeIndex] == 0U) {
                            continue;
                        }
                        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                        const auto& edge = grid.edges[edgeIndex];
                        const double signedAdvectionOutflow =
                            sign * workspace.edgeAdvectionMassExchangeKilograms[edgeIndex];
                        if (signedAdvectionOutflow < 0.0) {
                            const std::uint32_t upwindCell =
                                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                            const double upwindEnthalpy = workspace.specificEnthalpyJoulesPerKilogram[upwindCell];
                            if (upwindEnthalpy < meanSpecificEnthalpy) {
                                rawDownwellingCoolingEnergy +=
                                    (-signedAdvectionOutflow) * (meanSpecificEnthalpy - upwindEnthalpy);
                            }
                        }
                        if (hasSuperadiabaticOverturning) {
                            const double signedMantleOutflow =
                                sign * workspace.edgeMantleMassExchangeKilograms[edgeIndex];
                            if (signedMantleOutflow < 0.0) {
                                rawDownwellingCoolingEnergy += (-signedMantleOutflow) * upwellingDeltaEnthalpy *
                                                               openSurfaceOverturningTransmission;
                            }
                        }
                    }
                    const double gatedCoolingEnergy = rawDownwellingCoolingEnergy * coldDownwellingHeadroom;
                    const double availableCoolingHeadroomEnergy =
                        0.50 * std::max(0.0, columns.mantleMassKilograms[cellIndex]) *
                        std::max(0.0, currentEnthalpy - downwellingHardFloorEnthalpy);
                    workspace.cellOverturningCoolingScale[cellIndex] =
                        gatedCoolingEnergy > availableCoolingHeadroomEnergy
                            ? (availableCoolingHeadroomEnergy / gatedCoolingEnergy)
                            : 1.0;
                }
            });
    }

    planetColumns::dispatchDeterministicChunks(
        dispatchView.itemEdgeCount, dispatchView.dispatchEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t itemPosition = beginEdge; itemPosition < endEdge; ++itemPosition) {
                const std::size_t edgeIndex =
                    activeSubsetOnly ? static_cast<std::size_t>(dispatchView.activeEdgesPointer[itemPosition])
                                     : itemPosition;
                const auto& edge = grid.edges[edgeIndex];
                const double advectionMassExchange = workspace.edgeAdvectionMassExchangeKilograms[edgeIndex];
                const std::uint32_t advectionUpwindCell =
                    (advectionMassExchange >= 0.0) ? edge.firstCellIndex : edge.secondCellIndex;
                const double upwindEnthalpy = workspace.specificEnthalpyJoulesPerKilogram[advectionUpwindCell];
                double energyFlux = advectionMassExchange * (upwindEnthalpy - meanSpecificEnthalpy);
                if (hasDownwellingFloor && upwindEnthalpy < meanSpecificEnthalpy && advectionMassExchange != 0.0) {
                    const std::uint32_t advectionDownwindCell =
                        (advectionMassExchange >= 0.0) ? edge.secondCellIndex : edge.firstCellIndex;
                    const double coldDownwellingHeadroom =
                        math::evaluateSmoothStep(downwellingHardFloorEnthalpy, downwellingSoftFloorEnthalpy,
                                                 workspace.specificEnthalpyJoulesPerKilogram[advectionDownwindCell]);
                    energyFlux *=
                        coldDownwellingHeadroom * workspace.cellOverturningCoolingScale[advectionDownwindCell];
                }

                if (hasSuperadiabaticOverturning) {
                    const double mantleMassExchange = workspace.edgeMantleMassExchangeKilograms[edgeIndex];
                    if (mantleMassExchange != 0.0) {
                        const std::uint32_t mantleDownwindCell =
                            (mantleMassExchange >= 0.0) ? edge.secondCellIndex : edge.firstCellIndex;
                        const double openSurfaceOverturningTransmission =
                            hasInsulatingLidFactor
                                ? (1.0 - workspace.cellInsulatingLidBlanketingFactor[mantleDownwindCell])
                                : 1.0;
                        const double coldDownwellingHeadroom =
                            math::evaluateSmoothStep(downwellingHardFloorEnthalpy, downwellingSoftFloorEnthalpy,
                                                     workspace.specificEnthalpyJoulesPerKilogram[mantleDownwindCell]);
                        const double coolingScale =
                            hasDownwellingFloor ? workspace.cellOverturningCoolingScale[mantleDownwindCell] : 1.0;
                        energyFlux -= mantleMassExchange * upwellingDeltaEnthalpy * openSurfaceOverturningTransmission *
                                      coldDownwellingHeadroom * coolingScale;
                    }
                }
                workspace.edgeEnergyFluxJoules[edgeIndex] = energyFlux;
            }
        });

    commitPositivityLimitedAntisymmetricEdgeEnergyFluxes(columns, context, workspace, workQueue, activeSubsetOnly);
}

} // namespace derivean::simulation::columnMantle::detail
