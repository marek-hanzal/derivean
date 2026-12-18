// Cohesive multidimensional Flux-Corrected Transport stratigraphic advection kernel (~1029 lines):
// combines 4th-order spherical parallel-transported finite-volume fluxes and 3-stage strong-stability-preserving
// Runge-Kutta time integration (Shu & Osher 1988) with Zalesak (1979) Eq. 14-17 local neighborhood extrema limiting,
// joint multi-species antidiffusive sharpening under non-negativity and exact sum equality to approved total face
// volume flux (sum_s F_{e,s} == F_{e,total}), strict donor realizability, multi-species CSR gather, and
// bitwise-independent provenance transport.
#include "crustal-surface/fn/AdvectStratigraphyFluxCorrected.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalSurface {
namespace {

void computeGreenGaussTangentGradients(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                       std::span<const double> sourceThicknessMeters,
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
                                  std::span<const double> sourceThicknessMeters,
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
                                                  std::span<const double> edgeVolumes,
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
                                  std::size_t edgeCount, std::span<const double> sourceThicknessMeters,
                                  LayerAdvectionScratch& scratch, core::WorkQueue* workQueue) {
    computeGreenGaussTangentGradients(stencil, cellCount, sourceThicknessMeters, scratch.gradientEastPerMeter,
                                      scratch.gradientNorthPerMeter, workQueue);
    computeFourthOrderEdgeFluxes(stencil, edgeCount, sourceThicknessMeters, scratch.gradientEastPerMeter,
                                 scratch.gradientNorthPerMeter, scratch.stageEdgeVolumesCubicMeters, workQueue);
}

// Runs the 3-stage SSP-RK3 4th-order finite-volume flux integrator on a single non-negative scalar thickness field,
// writing clamped non-negative high-order edge volumes into highOrderEdgeVolumesOut.
void computeThreeStageHighOrderEdgeFluxes(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                          std::size_t edgeCount, std::span<const double> priorFieldMeters,
                                          LayerAdvectionScratch& scratch, std::span<double> highOrderEdgeVolumesOut,
                                          core::WorkQueue* workQueue) {
    evaluateFourthOrderFluxStage(stencil, cellCount, edgeCount, priorFieldMeters, scratch, workQueue);
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                scratch.highOrderAccumulatedEdgeVolumesCubicMeters[edgeIndex] =
                    (1.0 / 6.0) * scratch.stageEdgeVolumesCubicMeters[edgeIndex];
            }
        });
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double stageNetVolume =
                    computeCellNetIncomingVolume(stencil, cellIndex, scratch.stageEdgeVolumesCubicMeters);
                scratch.stageOneThicknessMeters[cellIndex] =
                    priorFieldMeters[cellIndex] + (stageNetVolume * stencil.inverseCellAreaPerSquareMeter[cellIndex]);
            }
        });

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
                    (0.75 * priorFieldMeters[cellIndex]) + (0.25 * stageTwoPredictor);
            }
        });

    evaluateFourthOrderFluxStage(stencil, cellCount, edgeCount, scratch.stageTwoThicknessMeters, scratch, workQueue);
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                highOrderEdgeVolumesOut[edgeIndex] =
                    std::max(0.0, scratch.highOrderAccumulatedEdgeVolumesCubicMeters[edgeIndex] +
                                      ((2.0 / 3.0) * scratch.stageEdgeVolumesCubicMeters[edgeIndex]));
            }
        });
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

    // Stage 1..3: 3-stage SSP-RK3 4th-order high-order edge flux + low-order upwind baseline + antidiffusive flux.
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double flowArea = stencil.edgeSafeFlowAreaSquareMeters[edgeIndex];
                scratch.lowOrderEdgeVolumesCubicMeters[edgeIndex] =
                    (flowArea > 0.0)
                        ? (flowArea * scratch.priorThicknessDoubleMeters[stencil.edgeDonorCells[edgeIndex]])
                        : 0.0;
            }
        });
    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                double lowOutflow = 0.0;
                const double lowNetVolume = computeCellNetIncomingVolume(
                    stencil, cellIndex, scratch.lowOrderEdgeVolumesCubicMeters, &lowOutflow);
                const double inverseArea = stencil.inverseCellAreaPerSquareMeter[cellIndex];
                const double priorValue = scratch.priorThicknessDoubleMeters[cellIndex];
                scratch.lowOrderOutflowVolumesCubicMeters[cellIndex] = lowOutflow;
                scratch.lowOrderThicknessMeters[cellIndex] = std::max(0.0, priorValue + (lowNetVolume * inverseArea));
            }
        });
    computeThreeStageHighOrderEdgeFluxes(stencil, cellCount, edgeCount, scratch.priorThicknessDoubleMeters, scratch,
                                         scratch.antidiffusiveEdgeVolumesCubicMeters, workQueue);
    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                scratch.antidiffusiveEdgeVolumesCubicMeters[edgeIndex] -=
                    scratch.lowOrderEdgeVolumesCubicMeters[edgeIndex];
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

// Joint multi-species Zalesak (1979) Flux-Corrected Transport: sharpens all active species simultaneously under
// concentration monotonicity, donor realizability, non-negativity, and exact sum equality sum_s F_{e,s} == F_{e,total}.
template <typename CellGatherBody>
void dispatchLayerGatherChunks(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                               LayerAdvectionScratch& scratch, core::WorkQueue* workQueue,
                               CellGatherBody&& cellGatherBody) {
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
                cellGatherBody(currentCell, priorSlot, cellArea, inverseCellArea, priorCellThickness,
                               speciesThicknessByKey, localChunk, localBeforeVolume, localAfterVolume);
            }
            scratch.chunkBeforeVolumesCubicMeters[chunkIndex] = world::combined(localBeforeVolume);
            scratch.chunkAfterVolumesCubicMeters[chunkIndex] = world::combined(localAfterVolume);
        });
}

void applyJointMultiSpeciesFluxCorrectedGather(const PrecomputedAdvectionStencil& stencil,
                                               const SpeciesPropertyLookup& lookup, std::uint32_t cellCount,
                                               std::size_t edgeCount, std::uint32_t layerIndex,
                                               std::span<const std::uint8_t> activeSpeciesKeys, bool trackProvenance,
                                               CrustalSurfaceState& stateInOut, LayerAdvectionScratch& scratch,
                                               core::WorkQueue* workQueue) {
    const std::size_t activeSpeciesCount = activeSpeciesKeys.size();
    std::array<std::uint8_t, maximumIndexedSpeciesKey> keyToActiveSlot{};
    keyToActiveSlot.fill(0xFFU);
    std::array<double, maximumIndexedSpeciesKey> activeSpeciesDensities{};
    for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
        const std::uint8_t speciesKey = activeSpeciesKeys[speciesIndex];
        keyToActiveSlot[speciesKey] = static_cast<std::uint8_t>(speciesIndex);
        activeSpeciesDensities[speciesIndex] = speciesReferenceDensity(lookup, speciesKey);
    }

    const std::size_t cellStride = static_cast<std::size_t>(cellCount);
    const std::size_t totalCellSpeciesSlots = activeSpeciesCount * cellStride;
    const std::size_t totalEdgeSpeciesSlots = activeSpeciesCount * edgeCount;
    scratch.approvedTotalEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.approvedNewTotalThicknessMeters.resize(cellCount);
    scratch.speciesPriorThicknessMeters.resize(totalCellSpeciesSlots);
    scratch.speciesLowOrderThicknessMeters.resize(totalCellSpeciesSlots);
    scratch.speciesLowOrderOutflowVolumesCubicMeters.resize(totalCellSpeciesSlots);
    scratch.speciesPositiveLimitRatios.resize(totalCellSpeciesSlots);
    scratch.speciesNegativeLimitRatios.resize(totalCellSpeciesSlots);
    scratch.speciesDonorOutflowLimitRatios.resize(totalCellSpeciesSlots);
    scratch.speciesLowOrderEdgeVolumesCubicMeters.resize(totalEdgeSpeciesSlots);
    scratch.speciesHighOrderEdgeVolumesCubicMeters.resize(totalEdgeSpeciesSlots);
    scratch.speciesAntidiffusiveEdgeVolumesCubicMeters.resize(totalEdgeSpeciesSlots);
    scratch.jointEdgeLimiterRatios.resize(edgeCount);

    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                scratch.approvedTotalEdgeVolumesCubicMeters[edgeIndex] = std::max(
                    0.0, scratch.donorOutflowScales[donorCell] * scratch.acceptedEdgeVolumesCubicMeters[edgeIndex]);
            }
        });

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            std::array<double, maximumIndexedSpeciesKey> cellSpeciesByKey{};
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const double priorCellThickness = scratch.priorThicknessDoubleMeters[currentCell];
                const double inverseCellArea = stencil.inverseCellAreaPerSquareMeter[currentCell];
                const double outflowVolume = scratch.scaledOutflowVolumesCubicMeters[currentCell];
                double inflowVolume = 0.0;
                const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
                const std::uint32_t* incoming =
                    stencil.incomingEdges.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    inflowVolume += scratch.approvedTotalEdgeVolumesCubicMeters[incoming[slot]];
                }
                const double retainedThickness = std::max(0.0, priorCellThickness - (outflowVolume * inverseCellArea));
                scratch.approvedNewTotalThicknessMeters[currentCell] =
                    (inverseCellArea > 0.0) ? (retainedThickness + (inflowVolume * inverseCellArea))
                                            : priorCellThickness;

                for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
                    scratch.speciesPriorThicknessMeters[(speciesIndex * cellStride) + cellIndex] = 0.0;
                }
                if (priorCellThickness > 0.0) {
                    std::uint32_t speciesMask = 0U;
                    accumulateSnapshotLayerSpecies(scratch.snapshot, currentCell, priorCellThickness,
                                                   priorCellThickness, cellSpeciesByKey, speciesMask);
                    while (speciesMask != 0U) {
                        const auto key = static_cast<std::uint8_t>(std::countr_zero(speciesMask));
                        speciesMask &= speciesMask - 1U;
                        const std::uint8_t activeSlot = keyToActiveSlot[key];
                        if (activeSlot < activeSpeciesCount) {
                            scratch.speciesPriorThicknessMeters[(static_cast<std::size_t>(activeSlot) * cellStride) +
                                                                cellIndex] = cellSpeciesByKey[key];
                        }
                    }
                }
            }
        });

    for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
        const std::span<const double> priorSpeciesSpan(
            scratch.speciesPriorThicknessMeters.data() + (speciesIndex * cellStride), cellStride);
        const std::span<double> highOrderSpeciesSpan(
            scratch.speciesHighOrderEdgeVolumesCubicMeters.data() + (speciesIndex * edgeCount), edgeCount);
        computeThreeStageHighOrderEdgeFluxes(stencil, cellCount, edgeCount, priorSpeciesSpan, scratch,
                                             highOrderSpeciesSpan, workQueue);
    }

    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double approvedTotalFlux = scratch.approvedTotalEdgeVolumesCubicMeters[edgeIndex];
                if (!(approvedTotalFlux > 0.0)) {
                    for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
                        const std::size_t edgeSlot = (speciesIndex * edgeCount) + edgeIndex;
                        scratch.speciesLowOrderEdgeVolumesCubicMeters[edgeSlot] = 0.0;
                        scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[edgeSlot] = 0.0;
                    }
                    continue;
                }
                const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                double donorSpeciesThicknessSum = 0.0;
                double highOrderSpeciesFluxSum = 0.0;
                for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
                    donorSpeciesThicknessSum +=
                        scratch.speciesPriorThicknessMeters[(speciesIndex * cellStride) + donorCell];
                    highOrderSpeciesFluxSum += std::max(
                        0.0, scratch.speciesHighOrderEdgeVolumesCubicMeters[(speciesIndex * edgeCount) + edgeIndex]);
                }
                const double inverseDonorSum =
                    (donorSpeciesThicknessSum > 0.0) ? (1.0 / donorSpeciesThicknessSum) : 0.0;
                const double inverseHighSum = (highOrderSpeciesFluxSum > 0.0) ? (1.0 / highOrderSpeciesFluxSum) : 0.0;
                for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
                    const std::size_t edgeSlot = (speciesIndex * edgeCount) + edgeIndex;
                    const double donorSpeciesThickness =
                        scratch.speciesPriorThicknessMeters[(speciesIndex * cellStride) + donorCell];
                    const double lowOrderFlux =
                        (inverseDonorSum > 0.0) ? (approvedTotalFlux * donorSpeciesThickness * inverseDonorSum) : 0.0;
                    const double nonNegativeHighFlux =
                        std::max(0.0, scratch.speciesHighOrderEdgeVolumesCubicMeters[edgeSlot]);
                    const double targetHighOrderFlux = (inverseHighSum > 0.0)
                                                           ? (approvedTotalFlux * nonNegativeHighFlux * inverseHighSum)
                                                           : lowOrderFlux;
                    scratch.speciesLowOrderEdgeVolumesCubicMeters[edgeSlot] = lowOrderFlux;
                    scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[edgeSlot] = targetHighOrderFlux - lowOrderFlux;
                }
            }
        });

    for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
        const std::span<const double> lowOrderEdgeSpan(
            scratch.speciesLowOrderEdgeVolumesCubicMeters.data() + (speciesIndex * edgeCount), edgeCount);
        const std::size_t speciesCellOffset = speciesIndex * cellStride;
        dispatchStratigraphyAdvectionChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    double lowOutflow = 0.0;
                    const double lowNetVolume =
                        computeCellNetIncomingVolume(stencil, cellIndex, lowOrderEdgeSpan, &lowOutflow);
                    const double inverseArea = stencil.inverseCellAreaPerSquareMeter[cellIndex];
                    const double priorSpecies = scratch.speciesPriorThicknessMeters[speciesCellOffset + cellIndex];
                    scratch.speciesLowOrderOutflowVolumesCubicMeters[speciesCellOffset + cellIndex] = lowOutflow;
                    scratch.speciesLowOrderThicknessMeters[speciesCellOffset + cellIndex] =
                        std::max(0.0, priorSpecies + (lowNetVolume * inverseArea));
                }
            });
    }

    for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
        const std::size_t speciesCellOffset = speciesIndex * cellStride;
        const std::size_t speciesEdgeOffset = speciesIndex * edgeCount;
        dispatchStratigraphyAdvectionChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const double priorTotal = scratch.priorThicknessDoubleMeters[cellIndex];
                    const double newTotal = scratch.approvedNewTotalThicknessMeters[cellIndex];
                    const double priorSpecies = scratch.speciesPriorThicknessMeters[speciesCellOffset + cellIndex];
                    const double lowSpecies = scratch.speciesLowOrderThicknessMeters[speciesCellOffset + cellIndex];
                    double minimumConcentration = 1.0;
                    double maximumConcentration = 0.0;
                    bool hasAnyBound = false;
                    const auto foldConcentrationBound = [&](double speciesThickness, double totalThickness) noexcept {
                        if (totalThickness > 0.0) {
                            const double concentration = std::clamp(speciesThickness / totalThickness, 0.0, 1.0);
                            minimumConcentration = std::min(minimumConcentration, concentration);
                            maximumConcentration = std::max(maximumConcentration, concentration);
                            hasAnyBound = true;
                        }
                    };
                    foldConcentrationBound(priorSpecies, priorTotal);
                    foldConcentrationBound(lowSpecies, newTotal);

                    const std::uint8_t neighborCount = stencil.gradientNeighborCounts[cellIndex];
                    const GradientNeighborTerm* terms =
                        stencil.gradientNeighborTerms.data() + (cellIndex * maximumAdvectionNeighborsPerCell);
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t neighbor = terms[slot].neighborCellIndex;
                        foldConcentrationBound(scratch.speciesPriorThicknessMeters[speciesCellOffset + neighbor],
                                               scratch.priorThicknessDoubleMeters[neighbor]);
                        foldConcentrationBound(scratch.speciesLowOrderThicknessMeters[speciesCellOffset + neighbor],
                                               scratch.approvedNewTotalThicknessMeters[neighbor]);
                    }
                    if (!hasAnyBound) {
                        minimumConcentration = 0.0;
                        maximumConcentration = 0.0;
                    }

                    const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
                    const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
                    const std::uint8_t incomingCount = stencil.incomingCounts[cellIndex];
                    double positiveInflowSum = 0.0;
                    double positiveOutflowSum = 0.0;
                    double positiveDonorOutflowSum = 0.0;
                    for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                        const double antidiffusive =
                            scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[speciesEdgeOffset +
                                                                               stencil.outgoingEdges[baseSlot + slot]];
                        if (antidiffusive > 0.0) {
                            positiveOutflowSum += antidiffusive;
                            positiveDonorOutflowSum += antidiffusive;
                        } else if (antidiffusive < 0.0) {
                            positiveInflowSum += -antidiffusive;
                        }
                    }
                    for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                        const double antidiffusive =
                            scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[speciesEdgeOffset +
                                                                               stencil.incomingEdges[baseSlot + slot]];
                        if (antidiffusive > 0.0) {
                            positiveInflowSum += antidiffusive;
                        } else if (antidiffusive < 0.0) {
                            positiveOutflowSum += -antidiffusive;
                        }
                    }

                    const double cellArea = stencil.cellAreaSquareMeters[cellIndex];
                    const double maximumAllowedThickness = maximumConcentration * newTotal;
                    const double minimumAllowedThickness = minimumConcentration * newTotal;
                    const double allowableIncreaseVolume =
                        cellArea * std::max(0.0, maximumAllowedThickness - lowSpecies);
                    const double allowableDecreaseVolume =
                        cellArea * std::max(0.0, lowSpecies - minimumAllowedThickness);
                    const double allowableDonorOutflowVolume = std::max(
                        0.0, ((cellArea * priorSpecies) -
                              scratch.speciesLowOrderOutflowVolumesCubicMeters[speciesCellOffset + cellIndex]) *
                                 (1.0 - 1.0e-13));
                    scratch.speciesPositiveLimitRatios[speciesCellOffset + cellIndex] =
                        (positiveInflowSum > 0.0) ? std::min(1.0, allowableIncreaseVolume / positiveInflowSum) : 0.0;
                    scratch.speciesNegativeLimitRatios[speciesCellOffset + cellIndex] =
                        (positiveOutflowSum > 0.0) ? std::min(1.0, allowableDecreaseVolume / positiveOutflowSum) : 0.0;
                    scratch.speciesDonorOutflowLimitRatios[speciesCellOffset + cellIndex] =
                        (positiveDonorOutflowSum > 0.0)
                            ? std::min(1.0, allowableDonorOutflowVolume / positiveDonorOutflowSum)
                            : 1.0;
                }
            });
    }

    dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                if (!(scratch.approvedTotalEdgeVolumesCubicMeters[edgeIndex] > 0.0)) {
                    scratch.jointEdgeLimiterRatios[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                const std::uint32_t receiverCell = stencil.edgeReceiverCells[edgeIndex];
                double jointLimiter = 1.0;
                for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
                    const std::size_t speciesCellOffset = speciesIndex * cellStride;
                    const double antidiffusive =
                        scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[(speciesIndex * edgeCount) + edgeIndex];
                    if (antidiffusive > 0.0) {
                        jointLimiter = std::min(
                            {jointLimiter, scratch.speciesPositiveLimitRatios[speciesCellOffset + receiverCell],
                             scratch.speciesNegativeLimitRatios[speciesCellOffset + donorCell],
                             scratch.speciesDonorOutflowLimitRatios[speciesCellOffset + donorCell]});
                    } else if (antidiffusive < 0.0) {
                        jointLimiter =
                            std::min({jointLimiter, scratch.speciesPositiveLimitRatios[speciesCellOffset + donorCell],
                                      scratch.speciesNegativeLimitRatios[speciesCellOffset + receiverCell]});
                    }
                }
                scratch.jointEdgeLimiterRatios[edgeIndex] = std::clamp(jointLimiter, 0.0, 1.0);
            }
        });

    if (trackProvenance) {
        scratch.provenanceDonorOutflowMassesKilograms.resize(cellCount);
        scratch.provenanceIncomingFluxes.resize(static_cast<std::size_t>(cellCount) * maximumAdvectionNeighborsPerCell);
    }

    dispatchLayerGatherChunks(
        stencil, cellCount, scratch, workQueue,
        [&](std::uint32_t currentCell, std::uint32_t priorSlot, double cellArea, double inverseCellArea,
            double priorCellThickness, std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
            StratigraphyChunkInventory& localChunk, world::CompensatedSum& localBeforeVolume,
            world::CompensatedSum& localAfterVolume) {
            const std::size_t cellIndex = currentCell;
            const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
            const std::uint8_t outgoingCount = stencil.outgoingCounts[currentCell];
            const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
            const std::uint32_t* outgoing = stencil.outgoingEdges.data() + baseSlot;
            const std::uint32_t* incoming = stencil.incomingEdges.data() + baseSlot;

            if (trackProvenance) {
                double donorOutflowMass = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    const std::uint32_t edgeIndex = outgoing[slot];
                    const double limiter = scratch.jointEdgeLimiterRatios[edgeIndex];
                    for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
                        const std::size_t edgeSlot = (speciesIndex * edgeCount) + edgeIndex;
                        const double speciesEdgeFlux =
                            std::max(0.0, scratch.speciesLowOrderEdgeVolumesCubicMeters[edgeSlot] +
                                              (limiter * scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[edgeSlot]));
                        donorOutflowMass += speciesEdgeFlux * activeSpeciesDensities[speciesIndex];
                    }
                }
                scratch.provenanceDonorOutflowMassesKilograms[currentCell] = donorOutflowMass;
                ProvenanceIncomingCellFlux* destinationFluxes = scratch.provenanceIncomingFluxes.data() + baseSlot;
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    const double limiter = scratch.jointEdgeLimiterRatios[edgeIndex];
                    double incomingMass = 0.0;
                    for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
                        const std::size_t edgeSlot = (speciesIndex * edgeCount) + edgeIndex;
                        const double speciesEdgeFlux =
                            std::max(0.0, scratch.speciesLowOrderEdgeVolumesCubicMeters[edgeSlot] +
                                              (limiter * scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[edgeSlot]));
                        incomingMass += speciesEdgeFlux * activeSpeciesDensities[speciesIndex];
                    }
                    destinationFluxes[slot] = ProvenanceIncomingCellFlux{
                        .donorCellIndex = stencil.edgeDonorCells[edgeIndex],
                        .massKilograms = incomingMass,
                    };
                }
            }

            if (!(inverseCellArea > 0.0)) {
                preservePriorInventorySlotToChunk(scratch.snapshot.priorInventory, currentCell, priorSlot, localChunk);
                return;
            }
            world::accumulate(localBeforeVolume, priorCellThickness * cellArea);

            const double outflowVolume = scratch.scaledOutflowVolumesCubicMeters[currentCell];
            bool hasAnyIncoming = false;
            for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                if (scratch.approvedTotalEdgeVolumesCubicMeters[incoming[slot]] > 0.0) {
                    hasAnyIncoming = true;
                    break;
                }
            }
            if (!hasAnyIncoming && !(outflowVolume > 0.0)) {
                world::accumulate(localAfterVolume, priorCellThickness * cellArea);
                preservePriorInventorySlotToChunk(scratch.snapshot.priorInventory, currentCell, priorSlot, localChunk);
                return;
            }

            std::uint32_t activeSpeciesMask = 0U;
            double updatedCellVolume = 0.0;
            for (std::size_t speciesIndex = 0U; speciesIndex < activeSpeciesCount; ++speciesIndex) {
                const std::uint8_t speciesKey = activeSpeciesKeys[speciesIndex];
                const std::size_t speciesEdgeOffset = speciesIndex * edgeCount;
                double speciesOutflow = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    const std::uint32_t edgeIndex = outgoing[slot];
                    const std::size_t edgeSlot = speciesEdgeOffset + edgeIndex;
                    speciesOutflow += std::max(0.0, scratch.speciesLowOrderEdgeVolumesCubicMeters[edgeSlot] +
                                                        (scratch.jointEdgeLimiterRatios[edgeIndex] *
                                                         scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[edgeSlot]));
                }
                double speciesInflow = 0.0;
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    const std::size_t edgeSlot = speciesEdgeOffset + edgeIndex;
                    speciesInflow += std::max(0.0, scratch.speciesLowOrderEdgeVolumesCubicMeters[edgeSlot] +
                                                       (scratch.jointEdgeLimiterRatios[edgeIndex] *
                                                        scratch.speciesAntidiffusiveEdgeVolumesCubicMeters[edgeSlot]));
                }
                const double priorSpeciesVolume =
                    scratch.speciesPriorThicknessMeters[(speciesIndex * cellStride) + cellIndex] * cellArea;
                const double updatedSpeciesVolume = std::max(0.0, priorSpeciesVolume - speciesOutflow + speciesInflow);
                const double updatedSpeciesThickness = updatedSpeciesVolume * inverseCellArea;
                speciesThicknessByKey[speciesKey] = updatedSpeciesThickness;
                if (updatedSpeciesThickness > 0.0) {
                    activeSpeciesMask |= (1U << speciesKey);
                    updatedCellVolume += updatedSpeciesVolume;
                }
            }
            world::accumulate(localAfterVolume, updatedCellVolume);
            commitActiveSpeciesMaskToChunk(stateInOut, layerIndex, currentCell, speciesThicknessByKey,
                                           activeSpeciesMask, localChunk);
        });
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
    scratch.chunkActiveSpeciesMasks.assign(chunkCount, 0U);
    scratch.priorThicknessDoubleMeters.resize(cellCount);
    if (trackProvenance) {
        scratch.priorLayerDensitiesKilogramsPerCubicMeter.resize(cellCount);
    }

    dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) noexcept {
            std::uint32_t localSpeciesMask = 0U;
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const double thickness = std::max(static_cast<double>(priorThickness[currentCell]), 0.0);
                scratch.priorThicknessDoubleMeters[currentCell] = thickness;
                const std::uint32_t priorSlot = scratch.snapshot.priorInventorySlots.empty()
                                                    ? invalidStratigraphyInventorySlot
                                                    : scratch.snapshot.priorInventorySlots[currentCell];
                if (thickness > 0.0) {
                    if (priorSlot != invalidStratigraphyInventorySlot &&
                        priorSlot + 1U < scratch.snapshot.priorInventory.entryOffsets.size()) {
                        const std::uint32_t beginOffset = scratch.snapshot.priorInventory.entryOffsets[priorSlot];
                        const std::uint32_t endOffset = scratch.snapshot.priorInventory.entryOffsets[priorSlot + 1U];
                        for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                            const auto& entry = scratch.snapshot.priorInventory.speciesEntries[entryIndex];
                            if (entry.speciesKey > 0U && entry.speciesKey < maximumIndexedSpeciesKey &&
                                entry.thicknessMeters > 0.0F) {
                                localSpeciesMask |= (1U << entry.speciesKey);
                            }
                        }
                    } else {
                        const std::uint8_t primaryKey = scratch.snapshot.priorPrimarySpeciesKeys[currentCell];
                        const std::uint8_t secondaryKey = scratch.snapshot.priorSecondarySpeciesKeys[currentCell];
                        const std::uint8_t secondaryByte = scratch.snapshot.priorSecondaryFractionBytes[currentCell];
                        if (primaryKey > 0U && primaryKey < maximumIndexedSpeciesKey) {
                            localSpeciesMask |= (1U << primaryKey);
                        }
                        if (secondaryKey > 0U && secondaryKey < maximumIndexedSpeciesKey && secondaryByte > 0U) {
                            localSpeciesMask |= (1U << secondaryKey);
                        }
                    }
                }
                if (trackProvenance) {
                    scratch.priorLayerDensitiesKilogramsPerCubicMeter[currentCell] =
                        (thickness > 0.0) ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                                stateInOut, lookup, layerIndex, currentCell, priorSlot, true)
                                          : 0.0;
                }
            }
            scratch.chunkActiveSpeciesMasks[chunkIndex] = localSpeciesMask;
        });

    std::uint32_t layerActiveSpeciesMask = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        layerActiveSpeciesMask |= scratch.chunkActiveSpeciesMasks[chunkIndex];
    }
    std::array<std::uint8_t, maximumIndexedSpeciesKey> activeSpeciesKeys{};
    std::size_t activeSpeciesCount = 0U;
    std::uint32_t scanMask = layerActiveSpeciesMask;
    while (scanMask != 0U) {
        const auto key = static_cast<std::uint8_t>(std::countr_zero(scanMask));
        scanMask &= scanMask - 1U;
        if (key > 0U && key < maximumIndexedSpeciesKey) {
            activeSpeciesKeys[activeSpeciesCount++] = key;
        }
    }

    computeFluxCorrectedEdgeVolumes(stencil, cellCount, edgeCount, chunkCount, scratch, workQueue);

    const std::uint32_t provenanceReservoirIndex = provenanceReservoirIndexForStratigraphyLayer(layerIndex);
    const bool transportProvenance = trackProvenance && provenanceReservoirIndex < provenanceSolidLayerReservoirCount;

    if (activeSpeciesCount >= 2U) {
        applyJointMultiSpeciesFluxCorrectedGather(
            stencil, lookup, cellCount, edgeCount, layerIndex,
            std::span<const std::uint8_t>(activeSpeciesKeys.data(), activeSpeciesCount), transportProvenance,
            stateInOut, scratch, workQueue);
        assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[layerIndex],
                                             scratch.chunkInventories, workQueue);
        if (transportProvenance) {
            transportProvenanceReservoirAlongApprovedFluxes(
                stateInOut.provenanceState, provenanceReservoirIndex, scratch.provenanceDonorOutflowMassesKilograms,
                stencil.incomingCounts, scratch.provenanceIncomingFluxes, maximumAdvectionNeighborsPerCell, workQueue,
                &scratch.provenanceScratchArena);
        }
        return summarizeFluxCorrectedConservation(chunkCount, scratch);
    }

    // Single-species / empty-layer fast path (identical to joint multi-species FCT with zero extra work).
    dispatchLayerGatherChunks(
        stencil, cellCount, scratch, workQueue,
        [&](std::uint32_t currentCell, std::uint32_t priorSlot, double cellArea, double inverseCellArea,
            double priorCellThickness, std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
            StratigraphyChunkInventory& localChunk, world::CompensatedSum& localBeforeVolume,
            world::CompensatedSum& localAfterVolume) {
            if (!(inverseCellArea > 0.0)) {
                preservePriorInventorySlotToChunk(scratch.snapshot.priorInventory, currentCell, priorSlot, localChunk);
                return;
            }
            world::accumulate(localBeforeVolume, priorCellThickness * cellArea);

            const double outflowVolume = scratch.scaledOutflowVolumesCubicMeters[currentCell];
            const double retainedThickness = std::max(0.0, priorCellThickness - (outflowVolume * inverseCellArea));
            std::uint32_t activeSpeciesMask = 0U;
            bool hasAnyIncoming = false;
            double totalIncomingVolume = 0.0;
            const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
            const std::uint32_t* incoming = stencil.incomingEdges.data() +
                                            (static_cast<std::size_t>(currentCell) * maximumAdvectionNeighborsPerCell);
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
                preservePriorInventorySlotToChunk(scratch.snapshot.priorInventory, currentCell, priorSlot, localChunk);
                return;
            }
            commitActiveSpeciesMaskToChunk(stateInOut, layerIndex, currentCell, speciesThicknessByKey,
                                           activeSpeciesMask, localChunk);
        });

    assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[layerIndex], scratch.chunkInventories,
                                         workQueue);

    if (transportProvenance) {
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
