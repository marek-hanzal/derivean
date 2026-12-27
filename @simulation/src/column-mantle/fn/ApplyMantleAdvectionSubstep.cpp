#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"

#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnMantle::detail {

void commitPositivityLimitedAntisymmetricEdgeEnergyFluxes(planetColumns::PlanetColumns& columns,
                                                          const MantleAdvectionContext& context,
                                                          MantleTransportWorkspace& workspace,
                                                          core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    workspace.cellEnergyDeltaJoules.resize(cellCount);
    workspace.cellEnergyPositivityScale.resize(cellCount);
    workspace.chunkNeedsPositivityLimiting.assign(context.cellChunkCount, 0U);
    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localNeedsLimiting = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double energyDelta =
                    gatherAntisymmetricCellEnergyDelta(grid, workspace.edgeEnergyFluxJoules, cellIndex);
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
    for (const std::uint8_t flag : workspace.chunkNeedsPositivityLimiting) {
        if (flag != 0U) {
            needsPositivityLimiting = true;
            break;
        }
    }

    if (needsPositivityLimiting) {
        // Bound each cell's scale against its GROSS outgoing edge energy so reducing an upstream donor's flux can never
        // drive a downstream cell negative (guarantees E_i' >= 0.10 * E_i >= 0 on any graph with exact conservation).
        planetColumns::dispatchDeterministicChunks(
            cellCount, context.cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    double grossOutgoingEnergy = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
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
            edgeCount, context.edgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = grid.edges[edgeIndex];
                    const double flux = workspace.edgeEnergyFluxJoules[edgeIndex];
                    const std::uint32_t losingCell = (flux >= 0.0) ? edge.firstCellIndex : edge.secondCellIndex;
                    workspace.edgeEnergyFluxJoules[edgeIndex] = flux * workspace.cellEnergyPositivityScale[losingCell];
                }
            });
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double energyDelta =
                    needsPositivityLimiting
                        ? gatherAntisymmetricCellEnergyDelta(grid, workspace.edgeEnergyFluxJoules, cellIndex)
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
                                               MantleTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = columns.edgeCount();
    const double meanSpecificEnthalpy = context.meanSpecificEnthalpyJoulesPerKilogram;
    const double upwellingDeltaEnthalpy = context.upwellingDeltaSpecificEnthalpyJoulesPerKilogram;
    const double downwellingHardFloorEnthalpy = context.downwellingHardFloorSpecificEnthalpyJoulesPerKilogram;
    const double downwellingSoftFloorEnthalpy = context.downwellingSoftFloorSpecificEnthalpyJoulesPerKilogram;
    const bool hasSuperadiabaticOverturning = (upwellingDeltaEnthalpy > 0.0);

    // Strictly local antisymmetric 2-layer edge energy flux (zero global Robin-Hood correction, exact 0.0 J on
    // inactive antipodes):
    //   F_e = M_adv * (h_upwind - h_mean) - M_mantle * Delta_h_up * s_cold(h_downwind).
    // At hot poloidal upwellings (div v_m > 0), outflow exports (h_i - h_mean) while lower-channel return supplies
    // +Delta_h_up, equilibrating open-ocean plumes smoothly at full Delta_T_up (minus lateral eddy diffusion) instead
    // of choking at 0.20 * Delta_T_up; passive mid-ocean plate divergence (M_mantle == 0) relaxes cleanly to ambient
    // h_mean without phantom heating.
    planetColumns::dispatchDeterministicChunks(
        edgeCount, context.edgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const double advectionMassExchange = workspace.edgeAdvectionMassExchangeKilograms[edgeIndex];
                const std::uint32_t advectionUpwindCell =
                    (advectionMassExchange >= 0.0) ? edge.firstCellIndex : edge.secondCellIndex;
                double energyFlux =
                    advectionMassExchange *
                    (workspace.specificEnthalpyJoulesPerKilogram[advectionUpwindCell] - meanSpecificEnthalpy);

                if (hasSuperadiabaticOverturning) {
                    const double mantleMassExchange = workspace.edgeMantleMassExchangeKilograms[edgeIndex];
                    if (mantleMassExchange != 0.0) {
                        const std::uint32_t mantleDownwindCell =
                            (mantleMassExchange >= 0.0) ? edge.secondCellIndex : edge.firstCellIndex;
                        const double coldDownwellingHeadroom =
                            math::evaluateSmoothStep(downwellingHardFloorEnthalpy, downwellingSoftFloorEnthalpy,
                                                     workspace.specificEnthalpyJoulesPerKilogram[mantleDownwindCell]);
                        energyFlux -= mantleMassExchange * upwellingDeltaEnthalpy * coldDownwellingHeadroom;
                    }
                }
                workspace.edgeEnergyFluxJoules[edgeIndex] = energyFlux;
            }
        });

    commitPositivityLimitedAntisymmetricEdgeEnergyFluxes(columns, context, workspace, workQueue);
}

} // namespace derivean::simulation::columnMantle::detail
