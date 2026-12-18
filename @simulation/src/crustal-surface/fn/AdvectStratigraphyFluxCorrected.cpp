// Cohesive multidimensional Flux-Corrected Transport stratigraphic advection kernel (~445 lines):
// combines 4th-order spherical parallel-transported finite-volume fluxes and 3-stage strong-stability-preserving
// Runge-Kutta time integration (Shu & Osher 1988) with Zalesak (1979) Eq. 14-17 local neighborhood extrema limiting,
// strict donor realizability, multi-species CSR gather, and bitwise-independent provenance transport.
#include "crustal-surface/fn/AdvectStratigraphyFluxCorrected.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalSurface {
namespace {

void computeGreenGaussTangentGradients(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                       const std::vector<double>& sourceThicknessMeters,
                                       std::vector<double>& gradientEastOut, std::vector<double>& gradientNorthOut,
                                       core::WorkQueue* workQueue) {
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellThickness = sourceThicknessMeters[cellIndex];
                const std::uint8_t neighborCount = stencil.gradientNeighborCounts[cellIndex];
                const GradientNeighborTerm* terms =
                    stencil.gradientNeighborTerms.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                double gradientEast = 0.0;
                double gradientNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double difference = sourceThicknessMeters[terms[slot].neighborCellIndex] - cellThickness;
                    gradientEast += terms[slot].weightEastPerMeter * difference;
                    gradientNorth += terms[slot].weightNorthPerMeter * difference;
                }
                gradientEastOut[cellIndex] = gradientEast;
                gradientNorthOut[cellIndex] = gradientNorth;
            }
        });
}

void computeFourthOrderEdgeFluxes(const PrecomputedAdvectionStencil& stencil, std::size_t edgeCount,
                                  const std::vector<double>& sourceThicknessMeters,
                                  const std::vector<double>& gradientEast, const std::vector<double>& gradientNorth,
                                  std::vector<double>& edgeFluxOut, core::WorkQueue* workQueue) {
    constexpr double fourthOrderGradientWeight = 1.0 / 6.0;
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double flowArea = stencil.edgeSafeFlowAreaSquareMeters[edgeIndex];
                if (!(flowArea > 0.0)) {
                    edgeFluxOut[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t donor = stencil.edgeDonorCells[edgeIndex];
                const std::uint32_t receiver = stencil.edgeReceiverCells[edgeIndex];
                const double donorGradientTerm =
                    (gradientEast[donor] * stencil.edgeDonorToReceiverEastMeters[edgeIndex]) +
                    (gradientNorth[donor] * stencil.edgeDonorToReceiverNorthMeters[edgeIndex]);
                const double receiverGradientTerm =
                    (gradientEast[receiver] * stencil.edgeReceiverToDonorEastMeters[edgeIndex]) +
                    (gradientNorth[receiver] * stencil.edgeReceiverToDonorNorthMeters[edgeIndex]);
                const double reconstructedFaceThickness =
                    (0.5 * (sourceThicknessMeters[donor] + sourceThicknessMeters[receiver])) +
                    (fourthOrderGradientWeight * (donorGradientTerm + receiverGradientTerm));
                edgeFluxOut[edgeIndex] = flowArea * reconstructedFaceThickness;
            }
        });
}

[[nodiscard]] double computeCellNetIncomingVolume(const PrecomputedAdvectionStencil& stencil, std::size_t cellIndex,
                                                  const std::vector<double>& edgeVolumes,
                                                  double* totalOutflowVolumeOut = nullptr) noexcept {
    const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
    const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
    const std::uint8_t incomingCount = stencil.incomingCounts[cellIndex];
    double outflowSum = 0.0;
    for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
        outflowSum += edgeVolumes[stencil.outgoingEdges[baseSlot + slot]];
    }
    double inflowSum = 0.0;
    for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
        inflowSum += edgeVolumes[stencil.incomingEdges[baseSlot + slot]];
    }
    if (totalOutflowVolumeOut != nullptr) {
        *totalOutflowVolumeOut = outflowSum;
    }
    return inflowSum - outflowSum;
}

void evaluateFourthOrderFluxStage(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                  std::size_t edgeCount, const std::vector<double>& sourceThicknessMeters,
                                  LayerAdvectionScratch& scratch, core::WorkQueue* workQueue) {
    computeGreenGaussTangentGradients(stencil, cellCount, sourceThicknessMeters, scratch.gradientEastPerMeter,
                                      scratch.gradientNorthPerMeter, workQueue);
    computeFourthOrderEdgeFluxes(stencil, edgeCount, sourceThicknessMeters, scratch.gradientEastPerMeter,
                                 scratch.gradientNorthPerMeter, scratch.stageEdgeVolumesCubicMeters, workQueue);
}

void applyZalesakFluxCorrectionPass(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                    std::size_t edgeCount, LayerAdvectionScratch& scratch, core::WorkQueue* workQueue) {
    // Zalesak (1979) Eq. 14-17: compute local 1-ring neighborhood bounds over both prior and low-order solutions,
    // plus separate donor-volume realizability factor so incoming negative antidiffusive sharpening is never choked.
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double priorValue = scratch.priorThicknessDoubleMeters[cellIndex];
                const double lowOrderValue = scratch.lowOrderThicknessMeters[cellIndex];
                double maximumAllowedThickness = std::max(priorValue, lowOrderValue);
                double minimumAllowedThickness = std::min(priorValue, lowOrderValue);
                const std::uint8_t neighborCount = stencil.gradientNeighborCounts[cellIndex];
                const GradientNeighborTerm* terms =
                    stencil.gradientNeighborTerms.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighbor = terms[slot].neighborCellIndex;
                    maximumAllowedThickness =
                        std::max({maximumAllowedThickness, scratch.priorThicknessDoubleMeters[neighbor],
                                  scratch.lowOrderThicknessMeters[neighbor]});
                    minimumAllowedThickness =
                        std::min({minimumAllowedThickness, scratch.priorThicknessDoubleMeters[neighbor],
                                  scratch.lowOrderThicknessMeters[neighbor]});
                }
                minimumAllowedThickness = std::max(0.0, minimumAllowedThickness);

                const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
                const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
                const std::uint8_t incomingCount = stencil.incomingCounts[cellIndex];
                double positiveInflowSum = 0.0;
                double positiveOutflowSum = 0.0;
                double positiveDonorOutflowSum = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    const double antidiffusive =
                        scratch.antidiffusiveEdgeVolumesCubicMeters[stencil.outgoingEdges[baseSlot + slot]];
                    if (antidiffusive > 0.0) {
                        positiveOutflowSum += antidiffusive;
                        positiveDonorOutflowSum += antidiffusive;
                    } else if (antidiffusive < 0.0) {
                        positiveInflowSum += -antidiffusive;
                    }
                }
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const double antidiffusive =
                        scratch.antidiffusiveEdgeVolumesCubicMeters[stencil.incomingEdges[baseSlot + slot]];
                    if (antidiffusive > 0.0) {
                        positiveInflowSum += antidiffusive;
                    } else if (antidiffusive < 0.0) {
                        positiveOutflowSum += -antidiffusive;
                    }
                }

                const double cellArea = stencil.cellAreaSquareMeters[cellIndex];
                const double allowableIncreaseVolume =
                    cellArea * std::max(0.0, maximumAllowedThickness - lowOrderValue);
                const double allowableDecreaseVolume =
                    cellArea * std::max(0.0, lowOrderValue - minimumAllowedThickness);
                const double allowableDonorOutflowVolume =
                    std::max(0.0, (cellArea * priorValue) - scratch.lowOrderOutflowVolumesCubicMeters[cellIndex]);
                scratch.positiveLimitRatios[cellIndex] =
                    (positiveInflowSum > 0.0) ? std::min(1.0, allowableIncreaseVolume / positiveInflowSum) : 0.0;
                scratch.negativeLimitRatios[cellIndex] =
                    (positiveOutflowSum > 0.0) ? std::min(1.0, allowableDecreaseVolume / positiveOutflowSum) : 0.0;
                scratch.donorOutflowLimitRatios[cellIndex] =
                    (positiveDonorOutflowSum > 0.0)
                        ? std::min(1.0, allowableDonorOutflowVolume / positiveDonorOutflowSum)
                        : 1.0;
            }
        });

    // Zalesak (1979) Eq. 16: symmetric accepted edge flux F_fct = F_low + C * A.
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double flowArea = stencil.edgeSafeFlowAreaSquareMeters[edgeIndex];
                if (!(flowArea > 0.0)) {
                    scratch.acceptedEdgeVolumesCubicMeters[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t donor = stencil.edgeDonorCells[edgeIndex];
                const std::uint32_t receiver = stencil.edgeReceiverCells[edgeIndex];
                const double antidiffusive = scratch.antidiffusiveEdgeVolumesCubicMeters[edgeIndex];
                double limiter = 0.0;
                if (antidiffusive > 0.0) {
                    limiter = std::min({scratch.positiveLimitRatios[receiver], scratch.negativeLimitRatios[donor],
                                        scratch.donorOutflowLimitRatios[donor]});
                } else if (antidiffusive < 0.0) {
                    limiter = std::min(scratch.positiveLimitRatios[donor], scratch.negativeLimitRatios[receiver]);
                }
                scratch.acceptedEdgeVolumesCubicMeters[edgeIndex] =
                    std::max(0.0, scratch.lowOrderEdgeVolumesCubicMeters[edgeIndex] + (limiter * antidiffusive));
            }
        });
}

// Evaluates 3-stage SSP-RK3 4th-order finite-volume edge fluxes limited by Zalesak (1979) Eq. 14-17 bounds and
// 1-ULP donor outflow realizability from scratch.priorThicknessDoubleMeters into scratch.acceptedEdgeVolumesCubicMeters
// and scratch.donorOutflowScales / scratch.scaledOutflowVolumesCubicMeters.
void computeFluxCorrectedEdgeVolumes(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                     std::size_t edgeCount, std::size_t chunkCount, LayerAdvectionScratch& scratch,
                                     core::WorkQueue* workQueue) {
    scratch.lowOrderThicknessMeters.resize(cellCount);
    scratch.lowOrderOutflowVolumesCubicMeters.resize(cellCount);
    scratch.stageOneThicknessMeters.resize(cellCount);
    scratch.stageTwoThicknessMeters.resize(cellCount);
    scratch.gradientEastPerMeter.resize(cellCount);
    scratch.gradientNorthPerMeter.resize(cellCount);
    scratch.lowOrderEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.stageEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.highOrderAccumulatedEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.antidiffusiveEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.positiveLimitRatios.resize(cellCount);
    scratch.negativeLimitRatios.resize(cellCount);
    scratch.donorOutflowLimitRatios.resize(cellCount);
    scratch.acceptedEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.donorOutflowScales.resize(cellCount);
    scratch.scaledOutflowVolumesCubicMeters.resize(cellCount);
    scratch.chunkBeforeVolumesCubicMeters.assign(chunkCount, 0.0);
    scratch.chunkAfterVolumesCubicMeters.assign(chunkCount, 0.0);
    scratch.chunkSafetyScaleActivations.assign(chunkCount, 0U);

    // Stage 1: low-order upwind flux + 1st SSP-RK3 4th-order flux stage (Shu & Osher 1988).
    evaluateFourthOrderFluxStage(stencil, cellCount, edgeCount, scratch.priorThicknessDoubleMeters, scratch, workQueue);
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double flowArea = stencil.edgeSafeFlowAreaSquareMeters[edgeIndex];
                scratch.lowOrderEdgeVolumesCubicMeters[edgeIndex] =
                    (flowArea > 0.0)
                        ? (flowArea * scratch.priorThicknessDoubleMeters[stencil.edgeDonorCells[edgeIndex]])
                        : 0.0;
                scratch.highOrderAccumulatedEdgeVolumesCubicMeters[edgeIndex] =
                    (1.0 / 6.0) * scratch.stageEdgeVolumesCubicMeters[edgeIndex];
            }
        });
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                double lowOutflow = 0.0;
                const double lowNetVolume = computeCellNetIncomingVolume(
                    stencil, cellIndex, scratch.lowOrderEdgeVolumesCubicMeters, &lowOutflow);
                const double stageNetVolume =
                    computeCellNetIncomingVolume(stencil, cellIndex, scratch.stageEdgeVolumesCubicMeters);
                const double inverseArea = stencil.inverseCellAreaPerSquareMeter[cellIndex];
                const double priorValue = scratch.priorThicknessDoubleMeters[cellIndex];
                scratch.lowOrderOutflowVolumesCubicMeters[cellIndex] = lowOutflow;
                scratch.lowOrderThicknessMeters[cellIndex] = std::max(0.0, priorValue + (lowNetVolume * inverseArea));
                scratch.stageOneThicknessMeters[cellIndex] = priorValue + (stageNetVolume * inverseArea);
            }
        });

    // Stage 2: 2nd SSP-RK3 4th-order flux stage.
    evaluateFourthOrderFluxStage(stencil, cellCount, edgeCount, scratch.stageOneThicknessMeters, scratch, workQueue);
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                scratch.highOrderAccumulatedEdgeVolumesCubicMeters[edgeIndex] +=
                    (1.0 / 6.0) * scratch.stageEdgeVolumesCubicMeters[edgeIndex];
            }
        });
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double stageNetVolume =
                    computeCellNetIncomingVolume(stencil, cellIndex, scratch.stageEdgeVolumesCubicMeters);
                const double stageTwoPredictor = scratch.stageOneThicknessMeters[cellIndex] +
                                                 (stageNetVolume * stencil.inverseCellAreaPerSquareMeter[cellIndex]);
                scratch.stageTwoThicknessMeters[cellIndex] =
                    (0.75 * scratch.priorThicknessDoubleMeters[cellIndex]) + (0.25 * stageTwoPredictor);
            }
        });

    // Stage 3: 3rd SSP-RK3 flux stage + antidiffusive flux A = max(0, F_high) - F_low.
    evaluateFourthOrderFluxStage(stencil, cellCount, edgeCount, scratch.stageTwoThicknessMeters, scratch, workQueue);
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double highOrderFlux =
                    std::max(0.0, scratch.highOrderAccumulatedEdgeVolumesCubicMeters[edgeIndex] +
                                      ((2.0 / 3.0) * scratch.stageEdgeVolumesCubicMeters[edgeIndex]));
                scratch.antidiffusiveEdgeVolumesCubicMeters[edgeIndex] =
                    highOrderFlux - scratch.lowOrderEdgeVolumesCubicMeters[edgeIndex];
            }
        });

    applyZalesakFluxCorrectionPass(stencil, cellCount, edgeCount, scratch, workQueue);

    // 1-ULP donor outflow realizability guard (scale == 1.0 except floating-point rounding at exact zero-drain cliffs).
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
            std::uint32_t localActivations = 0U;
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
                if (outgoingCount == 0U) {
                    scratch.donorOutflowScales[cellIndex] = 1.0;
                    scratch.scaledOutflowVolumesCubicMeters[cellIndex] = 0.0;
                    continue;
                }
                const double availableVolume =
                    scratch.priorThicknessDoubleMeters[cellIndex] * stencil.cellAreaSquareMeters[cellIndex];
                if (!(availableVolume > 0.0)) {
                    scratch.donorOutflowScales[cellIndex] = 0.0;
                    scratch.scaledOutflowVolumesCubicMeters[cellIndex] = 0.0;
                    continue;
                }
                const std::uint32_t* outgoing =
                    stencil.outgoingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                double totalOutflowVolume = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    totalOutflowVolume += scratch.acceptedEdgeVolumesCubicMeters[outgoing[slot]];
                }
                double scale = 1.0;
                if (totalOutflowVolume > availableVolume && totalOutflowVolume > 0.0) {
                    scale = availableVolume / totalOutflowVolume;
                    ++localActivations;
                }
                scratch.donorOutflowScales[cellIndex] = scale;
                scratch.scaledOutflowVolumesCubicMeters[cellIndex] = scale * totalOutflowVolume;
            }
            scratch.chunkSafetyScaleActivations[chunkIndex] = localActivations;
        });
}

[[nodiscard]] FluxCorrectedAdvectionStepMetrics summarizeFluxCorrectedConservation(
    std::size_t chunkCount, const LayerAdvectionScratch& scratch) noexcept {
    world::CompensatedSum totalBeforeVolume{};
    world::CompensatedSum totalAfterVolume{};
    std::uint32_t totalSafetyActivations = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalBeforeVolume, scratch.chunkBeforeVolumesCubicMeters[chunkIndex]);
        world::accumulate(totalAfterVolume, scratch.chunkAfterVolumesCubicMeters[chunkIndex]);
        totalSafetyActivations += scratch.chunkSafetyScaleActivations[chunkIndex];
    }
    const double beforeVolume = world::combined(totalBeforeVolume);
    const double afterVolume = world::combined(totalAfterVolume);
    return FluxCorrectedAdvectionStepMetrics{
        .volumeConservationRelativeError =
            beforeVolume > 0.0 ? (std::abs(afterVolume - beforeVolume) / beforeVolume) : 0.0,
        .donorSafetyScaleActivationCount = totalSafetyActivations,
    };
}

} // namespace

FluxCorrectedAdvectionStepMetrics advectLayerFluxCorrectedTransport(
    const PrecomputedAdvectionStencil& stencil, const SpeciesPropertyLookup& lookup, std::uint32_t cellCount,
    std::size_t edgeCount, std::uint32_t layerIndex, CrustalSurfaceState& stateInOut, LayerAdvectionScratch& scratch,
    core::WorkQueue* workQueue) {
    const bool trackProvenance = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    captureStratigraphyLayerSnapshot(stateInOut, layerIndex, scratch.snapshot, workQueue);
    const auto& priorThickness = scratch.snapshot.priorThicknessMeters;

    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + stratigraphyAdvectionChunkSize - 1U) /
                                      stratigraphyAdvectionChunkSize);
    scratch.chunkInventories.resize(chunkCount);
    for (auto& chunk : scratch.chunkInventories) {
        chunk.cellIndices.clear();
        chunk.entryCounts.clear();
        chunk.speciesEntries.clear();
    }
    scratch.priorThicknessDoubleMeters.resize(cellCount);
    if (trackProvenance) {
        scratch.priorLayerDensitiesKilogramsPerCubicMeter.resize(cellCount);
    }

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const double thickness = std::max(static_cast<double>(priorThickness[currentCell]), 0.0);
                scratch.priorThicknessDoubleMeters[currentCell] = thickness;
                if (trackProvenance) {
                    const std::uint32_t priorSlot = scratch.snapshot.priorInventorySlots.empty()
                                                        ? invalidStratigraphyInventorySlot
                                                        : scratch.snapshot.priorInventorySlots[currentCell];
                    scratch.priorLayerDensitiesKilogramsPerCubicMeter[currentCell] =
                        (thickness > 0.0) ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                                stateInOut, lookup, layerIndex, currentCell, priorSlot, true)
                                          : 0.0;
                }
            }
        });

    computeFluxCorrectedEdgeVolumes(stencil, cellCount, edgeCount, chunkCount, scratch, workQueue);

    // Conservative parallel multi-species gather (exact 1T == NT bitwise parity).
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) {
            auto& localChunk = scratch.chunkInventories[chunkIndex];
            std::array<double, maximumIndexedSpeciesKey> speciesThicknessByKey{};
            world::CompensatedSum localBeforeVolume{};
            world::CompensatedSum localAfterVolume{};
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint32_t priorSlot = scratch.snapshot.priorInventorySlots.empty()
                                                    ? invalidStratigraphyInventorySlot
                                                    : scratch.snapshot.priorInventorySlots[currentCell];
                const double cellArea = stencil.cellAreaSquareMeters[currentCell];
                const double inverseCellArea = stencil.inverseCellAreaPerSquareMeter[currentCell];
                const double priorCellThickness = scratch.priorThicknessDoubleMeters[currentCell];
                if (!(inverseCellArea > 0.0)) {
                    preservePriorInventorySlotToChunk(scratch.snapshot.priorInventory, currentCell, priorSlot,
                                                      localChunk);
                    continue;
                }
                world::accumulate(localBeforeVolume, priorCellThickness * cellArea);

                const double outflowVolume = scratch.scaledOutflowVolumesCubicMeters[currentCell];
                const double retainedThickness = std::max(0.0, priorCellThickness - (outflowVolume * inverseCellArea));
                std::uint32_t activeSpeciesMask = 0U;
                bool hasAnyIncoming = false;
                double totalIncomingVolume = 0.0;
                const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
                const std::uint32_t* incoming =
                    stencil.incomingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                if (retainedThickness > 0.0 && (outflowVolume > 0.0 || incomingCount > 0U)) {
                    accumulateSnapshotLayerSpecies(scratch.snapshot, currentCell, priorCellThickness, retainedThickness,
                                                   speciesThicknessByKey, activeSpeciesMask);
                }
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                    const double edgeVolume =
                        scratch.donorOutflowScales[donorCell] * scratch.acceptedEdgeVolumesCubicMeters[edgeIndex];
                    if (!(edgeVolume > 0.0)) {
                        continue;
                    }
                    const double donorThickness = scratch.priorThicknessDoubleMeters[donorCell];
                    const double incomingThickness = edgeVolume * inverseCellArea;
                    if (donorThickness > 0.0 && incomingThickness > 0.0) {
                        hasAnyIncoming = true;
                        totalIncomingVolume += edgeVolume;
                        accumulateSnapshotLayerSpecies(scratch.snapshot, donorCell, donorThickness, incomingThickness,
                                                       speciesThicknessByKey, activeSpeciesMask);
                    }
                }
                world::accumulate(localAfterVolume, (retainedThickness * cellArea) + totalIncomingVolume);
                if (!hasAnyIncoming && !(outflowVolume > 0.0)) {
                    preservePriorInventorySlotToChunk(scratch.snapshot.priorInventory, currentCell, priorSlot,
                                                      localChunk);
                    continue;
                }
                commitActiveSpeciesMaskToChunk(stateInOut, layerIndex, currentCell, speciesThicknessByKey,
                                               activeSpeciesMask, localChunk);
            }
            scratch.chunkBeforeVolumesCubicMeters[chunkIndex] = world::combined(localBeforeVolume);
            scratch.chunkAfterVolumesCubicMeters[chunkIndex] = world::combined(localAfterVolume);
        });

    assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[layerIndex], scratch.chunkInventories,
                                         workQueue);

    const std::uint32_t provenanceReservoirIndex = provenanceReservoirIndexForStratigraphyLayer(layerIndex);
    if (trackProvenance && provenanceReservoirIndex < provenanceSolidLayerReservoirCount) {
        scratch.provenanceDonorOutflowMassesKilograms.resize(cellCount);
        scratch.provenanceIncomingFluxes.resize(static_cast<std::size_t>(cellCount) * maximumAdvectionNeighborsPerCell);
        dispatchStratigraphyAdvectionChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                    scratch.provenanceDonorOutflowMassesKilograms[currentCell] =
                        scratch.scaledOutflowVolumesCubicMeters[currentCell] *
                        scratch.priorLayerDensitiesKilogramsPerCubicMeter[currentCell];
                    const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
                    const std::uint32_t* incomingEdges =
                        stencil.incomingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                    ProvenanceIncomingCellFlux* destinationFluxes =
                        scratch.provenanceIncomingFluxes.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                    for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                        const std::uint32_t edgeIndex = incomingEdges[slot];
                        const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                        const double edgeVolume =
                            scratch.donorOutflowScales[donorCell] * scratch.acceptedEdgeVolumesCubicMeters[edgeIndex];
                        destinationFluxes[slot] = ProvenanceIncomingCellFlux{
                            .donorCellIndex = donorCell,
                            .massKilograms = edgeVolume * scratch.priorLayerDensitiesKilogramsPerCubicMeter[donorCell],
                        };
                    }
                }
            });
        transportProvenanceReservoirAlongApprovedFluxes(
            stateInOut.provenanceState, provenanceReservoirIndex, scratch.provenanceDonorOutflowMassesKilograms,
            stencil.incomingCounts, scratch.provenanceIncomingFluxes, maximumAdvectionNeighborsPerCell, workQueue,
            &scratch.provenanceScratchArena);
    }

    return summarizeFluxCorrectedConservation(chunkCount, scratch);
}

FluxCorrectedAdvectionStepMetrics advectExtensiveScalarFluxCorrectedTransport(
    const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount, std::size_t edgeCount,
    std::vector<float>& scalarThicknessMetersInOut, LayerAdvectionScratch& scratch, core::WorkQueue* workQueue) {
    if (cellCount == 0U || scalarThicknessMetersInOut.size() != cellCount) {
        return FluxCorrectedAdvectionStepMetrics{};
    }
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + stratigraphyAdvectionChunkSize - 1U) /
                                      stratigraphyAdvectionChunkSize);
    scratch.priorThicknessDoubleMeters.resize(cellCount);
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                scratch.priorThicknessDoubleMeters[cellIndex] =
                    std::max(static_cast<double>(scalarThicknessMetersInOut[cellIndex]), 0.0);
            }
        });

    computeFluxCorrectedEdgeVolumes(stencil, cellCount, edgeCount, chunkCount, scratch, workQueue);

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
            world::CompensatedSum localBeforeVolume{};
            world::CompensatedSum localAfterVolume{};
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const double cellArea = stencil.cellAreaSquareMeters[currentCell];
                const double inverseCellArea = stencil.inverseCellAreaPerSquareMeter[currentCell];
                const double priorValue = scratch.priorThicknessDoubleMeters[currentCell];
                if (!(inverseCellArea > 0.0)) {
                    continue;
                }
                world::accumulate(localBeforeVolume, priorValue * cellArea);
                const double outflowVolume = scratch.scaledOutflowVolumesCubicMeters[currentCell];
                const double retainedThickness = std::max(0.0, priorValue - (outflowVolume * inverseCellArea));
                double totalIncomingVolume = 0.0;
                const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
                const std::uint32_t* incoming =
                    stencil.incomingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                    const double edgeVolume =
                        scratch.donorOutflowScales[donorCell] * scratch.acceptedEdgeVolumesCubicMeters[edgeIndex];
                    if (edgeVolume > 0.0) {
                        totalIncomingVolume += edgeVolume;
                    }
                }
                const double updatedThickness = retainedThickness + (totalIncomingVolume * inverseCellArea);
                world::accumulate(localAfterVolume, (retainedThickness * cellArea) + totalIncomingVolume);
                scalarThicknessMetersInOut[currentCell] = static_cast<float>(updatedThickness);
            }
            scratch.chunkBeforeVolumesCubicMeters[chunkIndex] = world::combined(localBeforeVolume);
            scratch.chunkAfterVolumesCubicMeters[chunkIndex] = world::combined(localAfterVolume);
        });

    return summarizeFluxCorrectedConservation(chunkCount, scratch);
}

} // namespace derivean::simulation::crustalSurface
