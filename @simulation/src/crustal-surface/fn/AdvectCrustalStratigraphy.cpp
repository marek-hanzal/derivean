// Cohesive parallel 2nd-order TVD MUSCL-Hancock stratigraphic, damage & thermal-lithosphere advection driver (~1010
// lines): precomputes substep-invariant Voronoi Green-Gauss gradient weights and oriented edge stencils once per step,
// runs Van Leer (1979) / Darwish & Moukalled (2003) positivity-preserving conservative multi-species gather and
// strictly bounded intensive transport for plastic damage and oceanic cooling thickness (Parsons & Sclater 1977; Stein
// & Stein 1992), and orchestrates convergent subduction + offset arcs, petrology, and implicit ductile channel flow.
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t stratigraphyChunkSize = 2048U;
constexpr std::size_t maximumAdvectionNeighborsPerCell = 6U;

template <typename Callback>
void dispatchStratigraphyChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (count + stratigraphyChunkSize - 1U) / stratigraphyChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * stratigraphyChunkSize;
            const std::size_t end = std::min(begin + stratigraphyChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * stratigraphyChunkSize;
            const std::size_t end = std::min(begin + stratigraphyChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

struct GradientNeighborTerm {
    std::uint32_t neighborCellIndex = 0U;
    double weightEastPerMeter = 0.0;
    double weightNorthPerMeter = 0.0;
};

struct PrecomputedAdvectionStencil {
    std::vector<double> cellAreaSquareMeters;
    std::vector<double> inverseCellAreaPerSquareMeter;
    std::vector<std::uint8_t> gradientNeighborCounts;
    std::vector<GradientNeighborTerm> gradientNeighborTerms;
    std::vector<std::uint32_t> edgeDonorCells;
    std::vector<std::uint32_t> edgeReceiverCells;
    std::vector<double> edgeFlowAreaSquareMeters;
    std::vector<double> edgeCharacteristicFactors;
    std::vector<double> edgeDonorToReceiverEastMeters;
    std::vector<double> edgeDonorToReceiverNorthMeters;
    std::vector<std::uint8_t> outgoingCounts;
    std::vector<std::uint32_t> outgoingEdges;
    std::vector<std::uint8_t> incomingCounts;
    std::vector<std::uint32_t> incomingEdges;
};

struct LayerAdvectionScratch {
    StratigraphyLayerSnapshot snapshot;
    std::vector<StratigraphyChunkInventory> chunkInventories;
    std::vector<double> gradientEastPerMeter;
    std::vector<double> gradientNorthPerMeter;
    std::vector<double> requestedEdgeVolumesCubicMeters;
    std::vector<double> donorOutflowScales;
    std::vector<double> scaledOutflowVolumesCubicMeters;
    std::vector<double> chunkBeforeVolumesCubicMeters;
    std::vector<double> chunkAfterVolumesCubicMeters;
    std::vector<double> priorLayerDensitiesKilogramsPerCubicMeter;
    std::vector<double> provenanceDonorOutflowMassesKilograms;
    std::vector<ProvenanceIncomingCellFlux> provenanceIncomingFluxes;
};

PrecomputedAdvectionStencil buildPrecomputedAdvectionStencil(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                             double planetRadiusMeters,
                                                             std::span<const double> edgeNormalSpeedsMetersPerSecond,
                                                             double substepDurationSeconds,
                                                             core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const std::size_t cellSlotCount = static_cast<std::size_t>(cellCount) * maximumAdvectionNeighborsPerCell;

    PrecomputedAdvectionStencil stencil{
        .cellAreaSquareMeters = std::vector<double>(cellCount, 0.0),
        .inverseCellAreaPerSquareMeter = std::vector<double>(cellCount, 0.0),
        .gradientNeighborCounts = std::vector<std::uint8_t>(cellCount, 0U),
        .gradientNeighborTerms = std::vector<GradientNeighborTerm>(cellSlotCount),
        .edgeDonorCells = std::vector<std::uint32_t>(edgeCount, 0U),
        .edgeReceiverCells = std::vector<std::uint32_t>(edgeCount, 0U),
        .edgeFlowAreaSquareMeters = std::vector<double>(edgeCount, 0.0),
        .edgeCharacteristicFactors = std::vector<double>(edgeCount, 1.0),
        .edgeDonorToReceiverEastMeters = std::vector<double>(edgeCount, 0.0),
        .edgeDonorToReceiverNorthMeters = std::vector<double>(edgeCount, 0.0),
        .outgoingCounts = std::vector<std::uint8_t>(cellCount, 0U),
        .outgoingEdges = std::vector<std::uint32_t>(cellSlotCount, 0U),
        .incomingCounts = std::vector<std::uint8_t>(cellCount, 0U),
        .incomingEdges = std::vector<std::uint32_t>(cellSlotCount, 0U),
    };

    // Pass 1 (once per step): precompute Voronoi Green-Gauss gradient weights and incoming/outgoing edge tables.
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCellIndex = static_cast<std::uint32_t>(cellIndex);
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[currentCellIndex];
                const double inverseCellArea = cellArea > 0.0 ? (1.0 / cellArea) : 0.0;
                stencil.cellAreaSquareMeters[currentCellIndex] = cellArea;
                stencil.inverseCellAreaPerSquareMeter[currentCellIndex] = inverseCellArea;

                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCellIndex],
                                           static_cast<std::uint8_t>(maximumAdvectionNeighborsPerCell));
                const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
                const auto& eastTangent = surfaceGrid.cellEastTangents[currentCellIndex];
                const auto& northTangent = surfaceGrid.cellNorthTangents[currentCellIndex];

                std::uint8_t outgoingCount = 0U;
                std::uint8_t incomingCount = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCellIndex][slot];
                    const std::int8_t edgeSign = surfaceGrid.cellIncidentEdgeSigns[currentCellIndex][slot];
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t neighborCell =
                        (edge.firstCellIndex == currentCellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                    const core::Vector3Double& outwardTangent =
                        (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                    const double edgeLengthMeters = planetRadiusMeters * edge.edgeArcRadians;
                    const double halfLengthOverArea = 0.5 * edgeLengthMeters * inverseCellArea;
                    stencil.gradientNeighborTerms[baseSlot + slot] = GradientNeighborTerm{
                        .neighborCellIndex = neighborCell,
                        .weightEastPerMeter = halfLengthOverArea * core::computeDotProduct(outwardTangent, eastTangent),
                        .weightNorthPerMeter =
                            halfLengthOverArea * core::computeDotProduct(outwardTangent, northTangent),
                    };

                    const double outwardSpeed =
                        static_cast<double>(edgeSign) * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                    if (outwardSpeed > 0.0) {
                        stencil.outgoingEdges[baseSlot + outgoingCount++] = edgeIndex;
                    } else if (outwardSpeed < 0.0) {
                        stencil.incomingEdges[baseSlot + incomingCount++] = edgeIndex;
                    }
                }
                stencil.gradientNeighborCounts[currentCellIndex] = neighborCount;
                stencil.outgoingCounts[currentCellIndex] = outgoingCount;
                stencil.incomingCounts[currentCellIndex] = incomingCount;
            }
        });

    // Pass 2 (once per step): precompute oriented donor->receiver MUSCL-Hancock geometry & characteristic factors.
    dispatchStratigraphyChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double speed = edgeNormalSpeedsMetersPerSecond[edgeIndex];
                if (speed == 0.0) {
                    continue;
                }
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const bool firstIsDonor = speed > 0.0;
                const std::uint32_t donorCell = firstIsDonor ? edge.firstCellIndex : edge.secondCellIndex;
                const std::uint32_t receiverCell = firstIsDonor ? edge.secondCellIndex : edge.firstCellIndex;
                const core::Vector3Double& outwardFromDonor =
                    firstIsDonor ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const double positiveSpeed = std::abs(speed);
                const double edgeLengthMeters = planetRadiusMeters * edge.edgeArcRadians;
                const double centerArcRadians =
                    edge.centerArcRadians > 0.0
                        ? edge.centerArcRadians
                        : std::acos(std::clamp(core::computeDotProduct(surfaceGrid.cellDirections[donorCell],
                                                                       surfaceGrid.cellDirections[receiverCell]),
                                               -1.0, 1.0));
                const double centerDistanceMeters = std::max(planetRadiusMeters * centerArcRadians, 1.0);
                const double edgeCourant =
                    std::clamp((positiveSpeed * substepDurationSeconds) / centerDistanceMeters, 0.0, 1.0);

                stencil.edgeDonorCells[edgeIndex] = donorCell;
                stencil.edgeReceiverCells[edgeIndex] = receiverCell;
                stencil.edgeFlowAreaSquareMeters[edgeIndex] = positiveSpeed * edgeLengthMeters * substepDurationSeconds;
                stencil.edgeCharacteristicFactors[edgeIndex] = 1.0 - edgeCourant;
                stencil.edgeDonorToReceiverEastMeters[edgeIndex] =
                    centerDistanceMeters *
                    core::computeDotProduct(outwardFromDonor, surfaceGrid.cellEastTangents[donorCell]);
                stencil.edgeDonorToReceiverNorthMeters[edgeIndex] =
                    centerDistanceMeters *
                    core::computeDotProduct(outwardFromDonor, surfaceGrid.cellNorthTangents[donorCell]);
            }
        });

    return stencil;
}

double advectLayerSlopeLimitedGather(const PrecomputedAdvectionStencil& stencil, const SpeciesPropertyLookup& lookup,
                                     std::uint32_t cellCount, std::size_t edgeCount, std::uint32_t layerIndex,
                                     CrustalSurfaceState& stateInOut, LayerAdvectionScratch& scratch,
                                     core::WorkQueue* workQueue) {
    const bool trackProvenance = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    captureStratigraphyLayerSnapshot(stateInOut, layerIndex, scratch.snapshot, workQueue);
    const auto& priorThickness = scratch.snapshot.priorThicknessMeters;
    if (trackProvenance) {
        scratch.priorLayerDensitiesKilogramsPerCubicMeter.resize(cellCount);
        dispatchStratigraphyChunks(
            cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                    const std::uint32_t priorSlot = scratch.snapshot.priorInventorySlots.empty()
                                                        ? invalidStratigraphyInventorySlot
                                                        : scratch.snapshot.priorInventorySlots[currentCell];
                    scratch.priorLayerDensitiesKilogramsPerCubicMeter[currentCell] =
                        (priorThickness[currentCell] > 0.0F)
                            ? computeLayerDensityKilogramsPerCubicMeterWithSlot(stateInOut, lookup, layerIndex,
                                                                                currentCell, priorSlot, true)
                            : 0.0;
                }
            });
    }

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + stratigraphyChunkSize - 1U) / stratigraphyChunkSize);
    scratch.chunkInventories.resize(chunkCount);
    for (auto& chunk : scratch.chunkInventories) {
        chunk.cellIndices.clear();
        chunk.entryCounts.clear();
        chunk.speciesEntries.clear();
    }
    scratch.gradientEastPerMeter.resize(cellCount);
    scratch.gradientNorthPerMeter.resize(cellCount);
    scratch.requestedEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.donorOutflowScales.resize(cellCount);
    scratch.scaledOutflowVolumesCubicMeters.resize(cellCount);
    scratch.chunkBeforeVolumesCubicMeters.assign(chunkCount, 0.0);
    scratch.chunkAfterVolumesCubicMeters.assign(chunkCount, 0.0);

    // Substep Pass 1: Green-Gauss tangent gradient reconstruction per cell (exact zero on constant fields).
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellThickness = std::max(static_cast<double>(priorThickness[cellIndex]), 0.0);
                const std::uint8_t neighborCount = stencil.gradientNeighborCounts[cellIndex];
                const GradientNeighborTerm* terms =
                    stencil.gradientNeighborTerms.data() + cellIndex * maximumAdvectionNeighborsPerCell;
                double gradientEast = 0.0;
                double gradientNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double neighborThickness =
                        std::max(static_cast<double>(priorThickness[terms[slot].neighborCellIndex]), 0.0);
                    const double difference = neighborThickness - cellThickness;
                    gradientEast += terms[slot].weightEastPerMeter * difference;
                    gradientNorth += terms[slot].weightNorthPerMeter * difference;
                }
                scratch.gradientEastPerMeter[cellIndex] = gradientEast;
                scratch.gradientNorthPerMeter[cellIndex] = gradientNorth;
            }
        });

    // Substep Pass 2: 2nd-order TVD MUSCL-Hancock edge flux using Van Leer (1979) harmonic slope limiter and
    // Darwish & Moukalled (2003) unstructured Voronoi upwind slope projection.
    dispatchStratigraphyChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double flowArea = stencil.edgeFlowAreaSquareMeters[edgeIndex];
                if (!(flowArea > 0.0)) {
                    scratch.requestedEdgeVolumesCubicMeters[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t donor = stencil.edgeDonorCells[edgeIndex];
                const double donorThickness = std::max(static_cast<double>(priorThickness[donor]), 0.0);
                if (!(donorThickness > 0.0)) {
                    scratch.requestedEdgeVolumesCubicMeters[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t receiver = stencil.edgeReceiverCells[edgeIndex];
                const double receiverThickness = std::max(static_cast<double>(priorThickness[receiver]), 0.0);
                const double downwindJump = receiverThickness - donorThickness;
                const double centeredJump =
                    scratch.gradientEastPerMeter[donor] * stencil.edgeDonorToReceiverEastMeters[edgeIndex] +
                    scratch.gradientNorthPerMeter[donor] * stencil.edgeDonorToReceiverNorthMeters[edgeIndex];
                const double upwindJump = 2.0 * centeredJump - downwindJump;
                double limitedHalfSlope = 0.0;
                if (upwindJump * downwindJump > 0.0) {
                    limitedHalfSlope = (upwindJump * downwindJump) / (upwindJump + downwindJump);
                }
                const double reconstructedThickness =
                    std::clamp(donorThickness + stencil.edgeCharacteristicFactors[edgeIndex] * limitedHalfSlope, 0.0,
                               2.0 * donorThickness);
                scratch.requestedEdgeVolumesCubicMeters[edgeIndex] = flowArea * reconstructedThickness;
            }
        });

    // Substep Pass 3: Strictly positivity-preserving donor outflow scaling (exact opposite-sign edge flux
    // conservation).
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
                if (outgoingCount == 0U) {
                    scratch.donorOutflowScales[cellIndex] = 1.0;
                    scratch.scaledOutflowVolumesCubicMeters[cellIndex] = 0.0;
                    continue;
                }
                const double donorThickness = std::max(static_cast<double>(priorThickness[cellIndex]), 0.0);
                if (!(donorThickness > 0.0)) {
                    scratch.donorOutflowScales[cellIndex] = 0.0;
                    scratch.scaledOutflowVolumesCubicMeters[cellIndex] = 0.0;
                    continue;
                }
                const std::uint32_t* outgoing =
                    stencil.outgoingEdges.data() + cellIndex * maximumAdvectionNeighborsPerCell;
                double requestedOutflowVolume = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    requestedOutflowVolume += scratch.requestedEdgeVolumesCubicMeters[outgoing[slot]];
                }
                const double availableVolume = donorThickness * stencil.cellAreaSquareMeters[cellIndex];
                const double maximumSafeOutflow = 0.95 * availableVolume;
                const double scale = (requestedOutflowVolume > maximumSafeOutflow && requestedOutflowVolume > 0.0)
                                         ? (maximumSafeOutflow / requestedOutflowVolume)
                                         : 1.0;
                scratch.donorOutflowScales[cellIndex] = scale;
                scratch.scaledOutflowVolumesCubicMeters[cellIndex] = scale * requestedOutflowVolume;
            }
        });

    // Substep Pass 4: Parallel per-cell conservative multi-species gather (1T == NT bitwise identical).
    dispatchStratigraphyChunks(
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
                const auto preservePriorInventoryEntry = [&]() {
                    preservePriorInventorySlotToChunk(scratch.snapshot.priorInventory, currentCell, priorSlot,
                                                      localChunk);
                };

                const double cellArea = stencil.cellAreaSquareMeters[currentCell];
                const double inverseCellArea = stencil.inverseCellAreaPerSquareMeter[currentCell];
                const double priorCellThickness = std::max(static_cast<double>(priorThickness[currentCell]), 0.0);
                if (!(inverseCellArea > 0.0)) {
                    preservePriorInventoryEntry();
                    continue;
                }
                world::accumulate(localBeforeVolume, priorCellThickness * cellArea);

                const double outflowVolume = scratch.scaledOutflowVolumesCubicMeters[currentCell];
                const double retainedThickness = std::max(0.0, priorCellThickness - outflowVolume * inverseCellArea);
                std::uint32_t activeSpeciesMask = 0U;
                bool hasAnyIncoming = false;
                double totalIncomingVolume = 0.0;
                if (retainedThickness > 0.0) {
                    accumulateSnapshotLayerSpecies(scratch.snapshot, currentCell, priorCellThickness, retainedThickness,
                                                   speciesThicknessByKey, activeSpeciesMask);
                }

                const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
                const std::uint32_t* incoming =
                    stencil.incomingEdges.data() + cellIndex * maximumAdvectionNeighborsPerCell;
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                    const double edgeVolume =
                        scratch.donorOutflowScales[donorCell] * scratch.requestedEdgeVolumesCubicMeters[edgeIndex];
                    if (!(edgeVolume > 0.0)) {
                        continue;
                    }
                    const double donorThickness = std::max(static_cast<double>(priorThickness[donorCell]), 0.0);
                    const double incomingThickness = edgeVolume * inverseCellArea;
                    if (donorThickness > 0.0 && incomingThickness > 0.0) {
                        hasAnyIncoming = true;
                        totalIncomingVolume += edgeVolume;
                        accumulateSnapshotLayerSpecies(scratch.snapshot, donorCell, donorThickness, incomingThickness,
                                                       speciesThicknessByKey, activeSpeciesMask);
                    }
                }

                world::accumulate(localAfterVolume, retainedThickness * cellArea + totalIncomingVolume);
                if (!hasAnyIncoming && !(outflowVolume > 0.0)) {
                    preservePriorInventoryEntry();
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

    if (trackProvenance) {
        scratch.provenanceDonorOutflowMassesKilograms.resize(cellCount);
        scratch.provenanceIncomingFluxes.resize(static_cast<std::size_t>(cellCount) * maximumAdvectionNeighborsPerCell);
        dispatchStratigraphyChunks(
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
                            scratch.donorOutflowScales[donorCell] * scratch.requestedEdgeVolumesCubicMeters[edgeIndex];
                        const double edgeMass =
                            edgeVolume * scratch.priorLayerDensitiesKilogramsPerCubicMeter[donorCell];
                        destinationFluxes[slot] = ProvenanceIncomingCellFlux{
                            .donorCellIndex = donorCell,
                            .massKilograms = edgeMass,
                        };
                    }
                }
            });
        transportProvenanceAlongApprovedFluxes(
            stateInOut.provenanceState, scratch.provenanceDonorOutflowMassesKilograms, stencil.incomingCounts,
            scratch.provenanceIncomingFluxes, maximumAdvectionNeighborsPerCell, workQueue);
    }

    world::CompensatedSum totalBeforeVolume{};
    world::CompensatedSum totalAfterVolume{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalBeforeVolume, scratch.chunkBeforeVolumesCubicMeters[chunkIndex]);
        world::accumulate(totalAfterVolume, scratch.chunkAfterVolumesCubicMeters[chunkIndex]);
    }
    const double beforeVolume = world::combined(totalBeforeVolume);
    const double afterVolume = world::combined(totalAfterVolume);
    return beforeVolume > 0.0 ? (std::abs(afterVolume - beforeVolume) / beforeVolume) : 0.0;
}

// Strictly bounded 2nd-order TVD MUSCL-Hancock intensive material transport for inherited scalar fields
// (plasticDamage and oceanic thermal lithosphere thickness). Pure mechanical divergence without magmatic asthenosphere
// upwelling preserves material properties until explicit McKenzie & Bickle (1988) decompression ridge accretion resets
// newly opened seafloor area (Bercovici & Ricard 2014; Parsons & Sclater 1977; Stein & Stein 1992; Van Leer 1979).
void advectIntensiveScalarSlopeLimitedGather(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                             std::size_t edgeCount, std::vector<float>& scalarFieldInOut,
                                             double minimumValue, double maximumValue, LayerAdvectionScratch& scratch,
                                             core::WorkQueue* workQueue) {
    std::vector<float> priorValues = scalarFieldInOut;
    scratch.gradientEastPerMeter.resize(cellCount);
    scratch.gradientNorthPerMeter.resize(cellCount);
    scratch.requestedEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.donorOutflowScales.resize(cellCount);
    scratch.scaledOutflowVolumesCubicMeters.resize(cellCount);

    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellValue =
                    std::clamp(static_cast<double>(priorValues[cellIndex]), minimumValue, maximumValue);
                const std::uint8_t neighborCount = stencil.gradientNeighborCounts[cellIndex];
                const GradientNeighborTerm* terms =
                    stencil.gradientNeighborTerms.data() + cellIndex * maximumAdvectionNeighborsPerCell;
                double gradientEast = 0.0;
                double gradientNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double neighborValue = std::clamp(
                        static_cast<double>(priorValues[terms[slot].neighborCellIndex]), minimumValue, maximumValue);
                    const double difference = neighborValue - cellValue;
                    gradientEast += terms[slot].weightEastPerMeter * difference;
                    gradientNorth += terms[slot].weightNorthPerMeter * difference;
                }
                scratch.gradientEastPerMeter[cellIndex] = gradientEast;
                scratch.gradientNorthPerMeter[cellIndex] = gradientNorth;
            }
        });

    dispatchStratigraphyChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double flowArea = stencil.edgeFlowAreaSquareMeters[edgeIndex];
                if (!(flowArea > 0.0)) {
                    scratch.requestedEdgeVolumesCubicMeters[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t donor = stencil.edgeDonorCells[edgeIndex];
                const std::uint32_t receiver = stencil.edgeReceiverCells[edgeIndex];
                const double donorValue =
                    std::clamp(static_cast<double>(priorValues[donor]), minimumValue, maximumValue);
                const double receiverValue =
                    std::clamp(static_cast<double>(priorValues[receiver]), minimumValue, maximumValue);
                const double downwindJump = receiverValue - donorValue;
                const double centeredJump =
                    scratch.gradientEastPerMeter[donor] * stencil.edgeDonorToReceiverEastMeters[edgeIndex] +
                    scratch.gradientNorthPerMeter[donor] * stencil.edgeDonorToReceiverNorthMeters[edgeIndex];
                const double upwindJump = 2.0 * centeredJump - downwindJump;
                double limitedHalfSlope = 0.0;
                if (upwindJump * downwindJump > 0.0) {
                    limitedHalfSlope = (upwindJump * downwindJump) / (upwindJump + downwindJump);
                }
                const double minimumPairValue = std::min(donorValue, receiverValue);
                const double maximumPairValue = std::max(donorValue, receiverValue);
                const double reconstructedValue =
                    std::clamp(donorValue + stencil.edgeCharacteristicFactors[edgeIndex] * limitedHalfSlope,
                               minimumPairValue, maximumPairValue);
                scratch.requestedEdgeVolumesCubicMeters[edgeIndex] = reconstructedValue;
            }
        });

    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
                if (outgoingCount == 0U) {
                    scratch.donorOutflowScales[cellIndex] = 1.0;
                    scratch.scaledOutflowVolumesCubicMeters[cellIndex] = 0.0;
                    continue;
                }
                const std::uint32_t* outgoing =
                    stencil.outgoingEdges.data() + cellIndex * maximumAdvectionNeighborsPerCell;
                double requestedOutflowArea = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    requestedOutflowArea += stencil.edgeFlowAreaSquareMeters[outgoing[slot]];
                }
                const double maximumSafeOutflowArea = 0.95 * stencil.cellAreaSquareMeters[cellIndex];
                const double scale = (requestedOutflowArea > maximumSafeOutflowArea && requestedOutflowArea > 0.0)
                                         ? (maximumSafeOutflowArea / requestedOutflowArea)
                                         : 1.0;
                scratch.donorOutflowScales[cellIndex] = scale;
                scratch.scaledOutflowVolumesCubicMeters[cellIndex] = scale * requestedOutflowArea;
            }
        });

    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellArea = stencil.cellAreaSquareMeters[cellIndex];
                if (!(cellArea > 0.0)) {
                    continue;
                }
                const double retainedArea =
                    std::max(0.0, cellArea - scratch.scaledOutflowVolumesCubicMeters[cellIndex]);
                const double cellValue =
                    std::clamp(static_cast<double>(priorValues[cellIndex]), minimumValue, maximumValue);
                double weightedValueSum = retainedArea * cellValue;
                double totalWeightArea = retainedArea;
                const std::uint8_t incomingCount = stencil.incomingCounts[cellIndex];
                const std::uint32_t* incoming =
                    stencil.incomingEdges.data() + cellIndex * maximumAdvectionNeighborsPerCell;
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    const std::uint32_t donorCell = stencil.edgeDonorCells[edgeIndex];
                    const double incomingArea =
                        scratch.donorOutflowScales[donorCell] * stencil.edgeFlowAreaSquareMeters[edgeIndex];
                    if (incomingArea > 0.0) {
                        weightedValueSum += incomingArea * scratch.requestedEdgeVolumesCubicMeters[edgeIndex];
                        totalWeightArea += incomingArea;
                    }
                }
                if (totalWeightArea > 0.0) {
                    scalarFieldInOut[cellIndex] =
                        static_cast<float>(std::clamp(weightedValueSum / totalWeightArea, minimumValue, maximumValue));
                }
            }
        });
}

// Advances the advected 2D oceanic thermal boundary-layer thickness via the exact closed-form semigroup solution of
// Parsons & Sclater (1977) / Stein & Stein (1992) plate cooling d(H^2)/dt = 4 * kappa * (1 - (H / H_eq)^2) with
// kappa = 1.15e-6 m^2/s and H_eq = 95 km (~60 km at 30 Myr, ~85-90 km at 100 Myr), relaxing downward on molten magma
// oceans.
void advanceOceanicThermalLithosphereCooling(std::uint32_t cellCount, std::span<const double> fluidMobilityFactors,
                                             double durationSeconds, std::vector<float>& thermalThicknessMetersInOut,
                                             core::WorkQueue* workQueue) {
    if (!(durationSeconds > 0.0) || thermalThicknessMetersInOut.size() != cellCount) {
        return;
    }
    constexpr double effectiveThermalDiffusivitySquareMetersPerSecond = 1.15e-6;
    constexpr double asymptoticPlateThicknessMeters = 95000.0;
    constexpr double maximumThermalLithosphereThicknessMeters = 120000.0;
    constexpr double spreadingRidgeThicknessMeters = 4000.0;
    constexpr double magmaOceanRemeltTimescaleSeconds = 0.5e6 * chronology::secondsPerJulianYear;
    const bool hasFluidMobility = fluidMobilityFactors.size() == cellCount;
    const double baseCoolingRatePerSecond = (4.0 * effectiveThermalDiffusivitySquareMetersPerSecond) /
                                            (asymptoticPlateThicknessMeters * asymptoticPlateThicknessMeters);
    const double magmaRemeltDecay = std::exp(-std::min(durationSeconds / magmaOceanRemeltTimescaleSeconds, 60.0));

    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double solidCoherence =
                    hasFluidMobility ? std::clamp(1.0 - fluidMobilityFactors[cellIndex], 0.0, 1.0) : 1.0;
                const double currentThickness = std::clamp(static_cast<double>(thermalThicknessMetersInOut[cellIndex]),
                                                           0.0, maximumThermalLithosphereThicknessMeters);
                double updatedThickness = currentThickness;
                if (solidCoherence > 0.5) {
                    const double equilibriumThickness = asymptoticPlateThicknessMeters * solidCoherence;
                    const double equilibriumSquared = equilibriumThickness * equilibriumThickness;
                    const double decayFactor =
                        std::exp(-std::min(baseCoolingRatePerSecond * solidCoherence * durationSeconds, 60.0));
                    const double updatedSquared =
                        equilibriumSquared + (currentThickness * currentThickness - equilibriumSquared) * decayFactor;
                    updatedThickness = std::sqrt(std::max(updatedSquared, 0.0));
                } else {
                    const double targetMoltenThickness = spreadingRidgeThicknessMeters * solidCoherence;
                    updatedThickness =
                        targetMoltenThickness + (currentThickness - targetMoltenThickness) * magmaRemeltDecay;
                }
                thermalThicknessMetersInOut[cellIndex] =
                    static_cast<float>(std::clamp(updatedThickness, 0.0, maximumThermalLithosphereThicknessMeters));
            }
        });
}

} // namespace

std::vector<double> aggregateSurfaceCellQuantityToMantleColumns(
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, std::span<const double> cellQuantities) {
    std::vector<double> columnTotals;
    const std::size_t cellCount = cellQuantities.size();
    if (mapping.mantleColumnCount == 0U || cellCount == 0U) {
        return columnTotals;
    }
    const bool hasAreaPreservingWeights =
        mapping.barycentricMantleColumns.size() == cellCount && mapping.areaPreservingMantleWeights.size() == cellCount;
    const bool hasParentColumnFallback = mapping.parentMantleColumnBySurfaceCell.size() == cellCount;
    if (!hasAreaPreservingWeights && !hasParentColumnFallback) {
        return columnTotals;
    }

    std::vector<world::CompensatedSum> columnSums(mapping.mantleColumnCount);
    bool hasAnyPositive = false;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double value = cellQuantities[cellIndex];
        if (!(value > 0.0)) {
            continue;
        }
        if (hasAreaPreservingWeights) {
            const auto& stencilColumns = mapping.barycentricMantleColumns[cellIndex];
            const auto& stencilWeights = mapping.areaPreservingMantleWeights[cellIndex];
            double validWeightSum = 0.0;
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                if (stencilColumns[corner] < mapping.mantleColumnCount && stencilWeights[corner] > 0.0) {
                    validWeightSum += stencilWeights[corner];
                }
            }
            if (validWeightSum > 0.0) {
                const double inverseValidWeightSum = 1.0 / validWeightSum;
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    const std::uint32_t mantleColumn = stencilColumns[corner];
                    const double weight = stencilWeights[corner];
                    if (mantleColumn < mapping.mantleColumnCount && weight > 0.0) {
                        world::accumulate(columnSums[mantleColumn], value * (weight * inverseValidWeightSum));
                        hasAnyPositive = true;
                    }
                }
                continue;
            }
        }
        if (hasParentColumnFallback) {
            const std::uint32_t parentColumn = mapping.parentMantleColumnBySurfaceCell[cellIndex];
            if (parentColumn < mapping.mantleColumnCount) {
                world::accumulate(columnSums[parentColumn], value);
                hasAnyPositive = true;
            }
        }
    }
    if (hasAnyPositive) {
        columnTotals.resize(mapping.mantleColumnCount, 0.0);
        for (std::uint32_t columnIndex = 0U; columnIndex < mapping.mantleColumnCount; ++columnIndex) {
            columnTotals[columnIndex] = world::combined(columnSums[columnIndex]);
        }
    }
    return columnTotals;
}

StratigraphicPetrologySummary evolveCrustalStratigraphy(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, const CrustalSurfaceConfiguration& configuration,
    CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue, std::vector<double>* trenchFlexuralDrawdownMetersOut) {
    (void)depositNewlyDifferentiatedColumnCrust(surfaceGrid, mapping, inputs, stateInOut, workQueue, &lookup);

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    std::vector<double> edgeNormalSpeeds(edgeCount, 0.0);

    dispatchStratigraphyChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;
                const core::Vector3Double velocityFirst =
                    core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[first],
                                                       stateInOut.plateVelocityEastMetersPerSecond[first]),
                                     core::scaleVector(surfaceGrid.cellNorthTangents[first],
                                                       stateInOut.plateVelocityNorthMetersPerSecond[first]));
                const core::Vector3Double velocitySecond =
                    core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[second],
                                                       stateInOut.plateVelocityEastMetersPerSecond[second]),
                                     core::scaleVector(surfaceGrid.cellNorthTangents[second],
                                                       stateInOut.plateVelocityNorthMetersPerSecond[second]));
                edgeNormalSpeeds[edgeIndex] =
                    0.5 * (core::computeDotProduct(velocityFirst, edge.outwardTangentFromFirst) -
                           core::computeDotProduct(velocitySecond, edge.outwardTangentFromSecond));
            }
        });

    std::vector<double> cellOutflowCourant(cellCount, 0.0);
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                if (!(cellArea > 0.0)) {
                    continue;
                }
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
                double outflowRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                    const double outwardSpeed = edgeSign * edgeNormalSpeeds[edgeIndex];
                    if (outwardSpeed > 0.0) {
                        outflowRate += outwardSpeed * planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
                    }
                }
                cellOutflowCourant[cellIndex] = (outflowRate * durationSeconds) / cellArea;
            }
        });

    double maximumCourant = 0.0;
    for (double courant : cellOutflowCourant) {
        maximumCourant = std::max(maximumCourant, courant);
    }

    double accretedRidgeBasaltVolumeCubicMeters = 0.0;
    double accretedRidgeBasaltMassKilograms = 0.0;
    std::vector<double> columnRidgeAccretedBasaltMassKilograms;
    double maximumAdvectionRelativeError = 0.0;
    if (maximumCourant > 0.0 && durationSeconds > 0.0) {
        const double targetCourant = std::max(configuration.maximumAdvectionCourantNumber, 0.05);
        const std::uint32_t substepCount = static_cast<std::uint32_t>(
            std::clamp(std::ceil(maximumCourant / targetCourant), 1.0,
                       static_cast<double>(std::max<std::uint32_t>(configuration.maximumAdvectionSubsteps, 1U))));
        const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);
        const PrecomputedAdvectionStencil advectionStencil = buildPrecomputedAdvectionStencil(
            surfaceGrid, planetRadiusMeters, edgeNormalSpeeds, substepDurationSeconds, workQueue);
        LayerAdvectionScratch advectionScratch{};

        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
             ++layerIndex) {
            const bool layerHasMatter =
                std::ranges::any_of(stateInOut.layerThicknessMeters[layerIndex], [](float thickness) noexcept {
                    return thickness > 0.0F;
                });
            if (!layerHasMatter) {
                continue;
            }
            for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
                const double substepError =
                    advectLayerSlopeLimitedGather(advectionStencil, lookup, cellCount, edgeCount, layerIndex,
                                                  stateInOut, advectionScratch, workQueue);
                maximumAdvectionRelativeError = std::max(maximumAdvectionRelativeError, substepError);
            }
        }
        if (stateInOut.plasticDamage.size() == cellCount &&
            std::ranges::any_of(stateInOut.plasticDamage, [](float damage) noexcept {
                return damage > 0.0F;
            })) {
            for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
                advectIntensiveScalarSlopeLimitedGather(advectionStencil, cellCount, edgeCount,
                                                        stateInOut.plasticDamage, 0.0, 1.0, advectionScratch,
                                                        workQueue);
            }
        }
        if (stateInOut.thermalLithosphereThicknessMeters.size() == cellCount) {
            constexpr double maximumThermalLithosphereThicknessMeters = 120000.0;
            for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
                advectIntensiveScalarSlopeLimitedGather(
                    advectionStencil, cellCount, edgeCount, stateInOut.thermalLithosphereThicknessMeters, 0.0,
                    maximumThermalLithosphereThicknessMeters, advectionScratch, workQueue);
            }
        }

        // Physical decompression basalt accretion at active spreading ridges (McKenzie & Bickle 1988): hot upwelling
        // asthenosphere (T_mantle > T_solidus(0.5 GPa)) beneath diverging oceanic plates accretes up to ~7 km fresh
        // basalt into lowerCrustLayerIndex and couples plasticDamage dilution explicitly to the newly accreted rock.
        const auto* basementEquation = (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                                           ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                           : nullptr;
        const std::uint8_t ridgeMeltProductKey =
            (basementEquation != nullptr && basementEquation->partialMeltProductComponent > 0U &&
             basementEquation->partialMeltProductComponent < maximumIndexedSpeciesKey)
                ? static_cast<std::uint8_t>(basementEquation->partialMeltProductComponent)
                : 0U;
        const auto* ridgeMeltEquation = (ridgeMeltProductKey > 0U && ridgeMeltProductKey < maximumIndexedSpeciesKey)
                                            ? lookup.equations[ridgeMeltProductKey]
                                            : nullptr;
        const bool canAccreteRidgeBasalt =
            basementEquation != nullptr && ridgeMeltEquation != nullptr &&
            ridgeMeltEquation->conservedChemicalFamily != thermodynamics::volatileChemicalFamily &&
            !(ridgeMeltEquation->volatileCondensationTemperatureKelvin > 0.0) &&
            inputs.upperMantleTemperatureKelvin.size() == cellCount;

        if (canAccreteRidgeBasalt) {
            // McKenzie & Bickle (1988) / Langmuir et al. (1992) lithospheric lid effect: adiabatic decompression
            // melting terminates at the base of the local solid lithospheric lid P_LAB = max(0.5 GPa, rho_m * g *
            // H_lid), allowing genuine thin spreading ridges (H_lid ~ 4-15 km) to decompress to 0.5 GPa and accrete
            // ~7 km fresh basalt while thick cold 60-95 km oceanic plates suppress spontaneous mid-plate melting.
            constexpr double minimumRidgeDecompressionPressurePascals = 0.5e9;
            constexpr double referenceOceanicRidgeCrustThicknessMeters = 7000.0;
            constexpr double maximumThermalLithosphereThicknessMeters = 120000.0;
            const double minimumDecompressionSolidusKelvin =
                thermodynamics::solidusTemperatureKelvin(*basementEquation, minimumRidgeDecompressionPressurePascals);
            const double minimumDecompressionLiquidusKelvin =
                thermodynamics::liquidusTemperatureKelvin(*basementEquation, minimumRidgeDecompressionPressurePascals);
            const double minimumMeltingSpanKelvin =
                std::max(minimumDecompressionLiquidusKelvin - minimumDecompressionSolidusKelvin, 150.0);
            const double ridgeBasaltDensity = std::max(speciesReferenceDensity(lookup, ridgeMeltProductKey), 1.0);
            const bool hasFluidMobility = inputs.fluidMobilityFactors.size() == cellCount;
            const bool hasUpperMantleDivergence = inputs.upperMantleHorizontalDivergencesPerSecond.size() == cellCount;
            const bool hasUpperMantleDensity = inputs.upperMantleDensityKilogramsPerCubicMeter.size() == cellCount;
            const bool hasSurfaceGravity = inputs.surfaceGravityMetersPerSecondSquared.size() == cellCount;

            const auto& lowerCells = stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;
            const std::size_t chunkCount = std::max<std::size_t>(
                1U, (static_cast<std::size_t>(cellCount) + stratigraphyChunkSize - 1U) / stratigraphyChunkSize);
            std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkLowerUpdates(chunkCount);
            std::vector<double> chunkAccretedVolumes(chunkCount, 0.0);
            std::vector<double> chunkAccretedMasses(chunkCount, 0.0);
            std::vector<double> cellAccretedMassKilograms(cellCount, 0.0);

            dispatchStratigraphyChunks(
                cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) {
                    auto& localUpdates = chunkLowerUpdates[chunkIndex];
                    std::size_t lowerCursor =
                        findStratigraphyInventoryCursorStart(lowerCells, static_cast<std::uint32_t>(beginCell));
                    world::CompensatedSum localVolume{};
                    world::CompensatedSum localMass{};

                    for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                        const double cellArea = advectionStencil.cellAreaSquareMeters[currentCell];
                        if (!(cellArea > 0.0)) {
                            continue;
                        }
                        if (hasFluidMobility && inputs.fluidMobilityFactors[currentCell] >= 0.85) {
                            continue;
                        }
                        const double mantleTemperature = inputs.upperMantleTemperatureKelvin[currentCell];
                        if (!(mantleTemperature > minimumDecompressionSolidusKelvin)) {
                            continue;
                        }

                        const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
                        const std::uint8_t outgoingCount = advectionStencil.outgoingCounts[currentCell];
                        const std::uint8_t incomingCount = advectionStencil.incomingCounts[currentCell];
                        double substepOutflowArea = 0.0;
                        for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                            substepOutflowArea +=
                                advectionStencil
                                    .edgeFlowAreaSquareMeters[advectionStencil.outgoingEdges[baseSlot + slot]];
                        }
                        double substepInflowArea = 0.0;
                        for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                            substepInflowArea +=
                                advectionStencil
                                    .edgeFlowAreaSquareMeters[advectionStencil.incomingEdges[baseSlot + slot]];
                        }
                        const double netDivergentArea =
                            static_cast<double>(substepCount) * (substepOutflowArea - substepInflowArea);
                        if (!(netDivergentArea > 0.0)) {
                            continue;
                        }
                        const double divergentAreaFraction =
                            -std::expm1(-std::clamp(netDivergentArea / cellArea, 0.0, 20.0));
                        if (!(divergentAreaFraction > 1.0e-12)) {
                            continue;
                        }

                        const double existingLowerThickness = std::max(
                            static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][currentCell]),
                            0.0);
                        const double existingUpperThickness = std::max(
                            static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][currentCell]),
                            0.0);
                        const double existingTotalCrustThickness = existingLowerThickness + existingUpperThickness;
                        const double solidCoherence =
                            hasFluidMobility ? std::clamp(1.0 - inputs.fluidMobilityFactors[currentCell], 0.0, 1.0)
                                             : 1.0;
                        const double priorThermalThickness =
                            currentCell < stateInOut.thermalLithosphereThicknessMeters.size()
                                ? std::clamp(
                                      static_cast<double>(stateInOut.thermalLithosphereThicknessMeters[currentCell]),
                                      0.0, maximumThermalLithosphereThicknessMeters)
                                : 0.0;
                        const double cellDamage =
                            currentCell < stateInOut.plasticDamage.size()
                                ? std::clamp(static_cast<double>(stateInOut.plasticDamage[currentCell]), 0.0, 1.0)
                                : 0.0;
                        const double intactThermalLidFactor = 1.0 - cellDamage * cellDamage;
                        const double stretchedThermalThicknessMeters =
                            (1.0 - divergentAreaFraction) * priorThermalThickness;
                        const double effectiveLidThicknessMeters =
                            solidCoherence * std::max(intactThermalLidFactor * stretchedThermalThicknessMeters,
                                                      existingTotalCrustThickness);
                        const double localMantleDensity =
                            hasUpperMantleDensity
                                ? std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0)
                                : lookup.defaultMantleDensityKilogramsPerCubicMeter;
                        const double localGravity =
                            hasSurfaceGravity ? std::max(inputs.surfaceGravityMetersPerSecondSquared[currentCell], 0.1)
                                              : 9.81;
                        const double localDecompressionPressurePascals =
                            std::max(minimumRidgeDecompressionPressurePascals,
                                     localMantleDensity * localGravity * effectiveLidThicknessMeters);
                        const double localDecompressionSolidusKelvin = thermodynamics::solidusTemperatureKelvin(
                            *basementEquation, localDecompressionPressurePascals);
                        double accretedThicknessMeters = 0.0;
                        double seafloorCreationFraction = 0.0;
                        if (mantleTemperature > localDecompressionSolidusKelvin) {
                            const double localDecompressionLiquidusKelvin = thermodynamics::liquidusTemperatureKelvin(
                                *basementEquation, localDecompressionPressurePascals);
                            const double localMeltingSpanKelvin =
                                std::max(localDecompressionLiquidusKelvin - localDecompressionSolidusKelvin, 150.0);
                            const double decompressionSuperSolidusFraction = std::clamp(
                                (mantleTemperature - localDecompressionSolidusKelvin) / (0.25 * localMeltingSpanKelvin),
                                0.0, 1.0);
                            const double targetRidgeCrustThicknessMeters =
                                referenceOceanicRidgeCrustThicknessMeters * decompressionSuperSolidusFraction;
                            const double ridgeDeficitMeters =
                                std::max(0.0, targetRidgeCrustThicknessMeters - existingTotalCrustThickness);
                            accretedThicknessMeters =
                                std::min(divergentAreaFraction * targetRidgeCrustThicknessMeters, ridgeDeficitMeters);
                            seafloorCreationFraction =
                                targetRidgeCrustThicknessMeters > 0.0
                                    ? std::clamp(accretedThicknessMeters / targetRidgeCrustThicknessMeters, 0.0, 1.0)
                                    : 0.0;
                        }

                        // Couple hot 4 km spreading-ridge thermal rejuvenation strictly to actual super-solidus
                        // asthenospheric upwelling: (1) true seafloor creation when rifted crust thins below oceanic
                        // ridge thickness at the local stretched-lid solidus (McKenzie & Bickle 1988; Langmuir et al.
                        // 1992), and (2) active 3D mantle-upwelling convective thinning bounded by min(surface
                        // divergence, 3D mantle upwelling divergence) over hot asthenosphere.
                        const double upwellingSuperSolidusFraction = std::clamp(
                            (mantleTemperature - minimumDecompressionSolidusKelvin) / (0.25 * minimumMeltingSpanKelvin),
                            0.0, 1.0);
                        double mantleUpwellingThinningFraction = 0.0;
                        if (hasUpperMantleDivergence &&
                            inputs.upperMantleHorizontalDivergencesPerSecond[currentCell] > 0.0) {
                            const double mantleUpwellingAreaFraction = -std::expm1(-std::clamp(
                                inputs.upperMantleHorizontalDivergencesPerSecond[currentCell] * durationSeconds, 0.0,
                                20.0));
                            mantleUpwellingThinningFraction =
                                std::min(divergentAreaFraction, mantleUpwellingAreaFraction) *
                                upwellingSuperSolidusFraction;
                        }
                        const double rejuvenationAreaFraction =
                            std::max(seafloorCreationFraction, mantleUpwellingThinningFraction);
                        if (currentCell < stateInOut.thermalLithosphereThicknessMeters.size() &&
                            rejuvenationAreaFraction > 1.0e-12) {
                            constexpr double spreadingRidgeAccretionThicknessMeters = 4000.0;
                            const double rejuvenatedThermalThickness =
                                (1.0 - rejuvenationAreaFraction) * priorThermalThickness +
                                rejuvenationAreaFraction * spreadingRidgeAccretionThicknessMeters;
                            stateInOut.thermalLithosphereThicknessMeters[currentCell] = static_cast<float>(
                                std::clamp(rejuvenatedThermalThickness, 0.0, maximumThermalLithosphereThicknessMeters));
                        }

                        if (!(accretedThicknessMeters > 1.0e-6)) {
                            continue;
                        }

                        const std::uint32_t existingSlot =
                            advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, currentCell);
                        const SpeciesThicknessContribution ridgeBasaltEntry{
                            .speciesKey = ridgeMeltProductKey,
                            .thicknessMeters = accretedThicknessMeters,
                        };
                        mixLayerMultiSpeciesCompositionIntoBuffer(
                            stateInOut, lowerCrustLayerIndex, currentCell, existingLowerThickness,
                            std::span<const SpeciesThicknessContribution>(&ridgeBasaltEntry, 1U), localUpdates,
                            existingSlot, true);

                        if (currentCell < stateInOut.plasticDamage.size()) {
                            const double annealedDamage = annealDamageFromNewIntactCrustalEmplacement(
                                static_cast<double>(stateInOut.plasticDamage[currentCell]), existingTotalCrustThickness,
                                accretedThicknessMeters);
                            stateInOut.plasticDamage[currentCell] = static_cast<float>(annealedDamage);
                        }

                        const double addedVolume = accretedThicknessMeters * cellArea;
                        const double addedMass = addedVolume * ridgeBasaltDensity;
                        if (isCrustalProvenanceActive(stateInOut.provenanceState, cellCount)) {
                            injectMantleExtractionProvenance(stateInOut.provenanceState, currentCell, addedMass,
                                                             stateInOut.provenanceState.currentElapsedSeconds, false);
                        }
                        cellAccretedMassKilograms[currentCell] = addedMass;
                        world::accumulate(localVolume, addedVolume);
                        world::accumulate(localMass, addedMass);
                    }
                    chunkAccretedVolumes[chunkIndex] = world::combined(localVolume);
                    chunkAccretedMasses[chunkIndex] = world::combined(localMass);
                });

            applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex],
                                                 chunkLowerUpdates);

            world::CompensatedSum totalVolume{};
            world::CompensatedSum totalMass{};
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                world::accumulate(totalVolume, chunkAccretedVolumes[chunkIndex]);
                world::accumulate(totalMass, chunkAccretedMasses[chunkIndex]);
            }
            accretedRidgeBasaltVolumeCubicMeters = world::combined(totalVolume);
            accretedRidgeBasaltMassKilograms = world::combined(totalMass);

            if (accretedRidgeBasaltMassKilograms > 0.0) {
                columnRidgeAccretedBasaltMassKilograms =
                    aggregateSurfaceCellQuantityToMantleColumns(mapping, cellAccretedMassKilograms);
            }
        }
    }
    advanceOceanicThermalLithosphereCooling(cellCount, inputs.fluidMobilityFactors, durationSeconds,
                                            stateInOut.thermalLithosphereThicknessMeters, workQueue);

    // P1-02: Recompute post-advection, post-rejuvenation, post-cooling thermal negative buoyancy and consistent
    // lithosphere thickness before subduction, petrology, and channel flow so cooling and ridge rejuvenation take
    // effect on the same step (including Step 1 zero-to-cooled oceanic lid transitions).
    StratigraphyEvolutionInputs postCoolingInputs = inputs;
    std::vector<double> updatedThermalNegativeBuoyancyMass;
    std::vector<double> updatedLithosphereThicknessMeters;
    if (stateInOut.thermalLithosphereThicknessMeters.size() == cellCount) {
        const bool hasFluidMobility = inputs.fluidMobilityFactors.size() == cellCount;
        const bool hasBuoyancyPerThickness = inputs.thermalNegativeBuoyancyPerThicknessMeter.size() == cellCount;
        const bool canDeriveBuoyancyFallback = !hasBuoyancyPerThickness &&
                                               inputs.thermalNegativeBuoyancyMassPerSquareMeter.empty() &&
                                               inputs.upperMantleDensityKilogramsPerCubicMeter.size() == cellCount &&
                                               inputs.upperMantleTemperatureKelvin.size() == cellCount &&
                                               stateInOut.surfaceSkinTemperatureKelvin.size() == cellCount;
        if (hasBuoyancyPerThickness || canDeriveBuoyancyFallback) {
            updatedThermalNegativeBuoyancyMass.resize(cellCount, 0.0);
            const auto* basementEquation = (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                                               ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                               : nullptr;
            const double mantleThermalExpansion =
                (basementEquation != nullptr && basementEquation->thermalExpansionCoefficientPerKelvin > 0.0)
                    ? basementEquation->thermalExpansionCoefficientPerKelvin
                    : 3.0e-5;
            double lockupTemperatureKelvin = 0.0;
            bool hasLockupTemperature = false;
            if (basementEquation != nullptr) {
                const double solidusKelvin = basementEquation->solidus.referenceTemperatureKelvin;
                const double liquidusKelvin =
                    basementEquation->liquidus.has_value()
                        ? basementEquation->liquidus->referenceTemperatureKelvin
                        : (solidusKelvin + std::max(basementEquation->meltingBandKelvin, 50.0));
                lockupTemperatureKelvin =
                    solidusKelvin + std::clamp(basementEquation->meltPercolationThreshold, 0.0, 1.0) *
                                        std::max(0.0, liquidusKelvin - solidusKelvin);
                hasLockupTemperature = true;
            }
            dispatchStratigraphyChunks(
                cellCount, workQueue,
                [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                    for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        const double updatedThermalThickness =
                            std::max(static_cast<double>(stateInOut.thermalLithosphereThicknessMeters[cellIndex]), 0.0);
                        if (hasBuoyancyPerThickness) {
                            updatedThermalNegativeBuoyancyMass[cellIndex] =
                                std::max(inputs.thermalNegativeBuoyancyPerThicknessMeter[cellIndex], 0.0) *
                                updatedThermalThickness;
                        } else {
                            const double solidCoherence =
                                hasFluidMobility ? std::clamp(1.0 - inputs.fluidMobilityFactors[cellIndex], 0.0, 1.0)
                                                 : 1.0;
                            const double safeMantleDensity =
                                std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[cellIndex], 1.0);
                            const double skinTemperature = std::max(
                                static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
                            const double mantleTemperature = inputs.upperMantleTemperatureKelvin[cellIndex];
                            double solidBaseTemperature = mantleTemperature;
                            if (hasLockupTemperature && lockupTemperatureKelvin > skinTemperature) {
                                solidBaseTemperature = std::min(mantleTemperature, lockupTemperatureKelvin);
                            }
                            const double linearThermalDeficitKelvin =
                                0.5 * std::max(0.0, solidBaseTemperature - skinTemperature);
                            updatedThermalNegativeBuoyancyMass[cellIndex] = safeMantleDensity * mantleThermalExpansion *
                                                                            linearThermalDeficitKelvin *
                                                                            solidCoherence * updatedThermalThickness;
                        }
                    }
                });
            postCoolingInputs.thermalNegativeBuoyancyMassPerSquareMeter = updatedThermalNegativeBuoyancyMass;
        }
        if (inputs.lithosphereThicknessMeters.size() == cellCount) {
            updatedLithosphereThicknessMeters.resize(cellCount, 0.0);
            dispatchStratigraphyChunks(
                cellCount, workQueue,
                [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
                    for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                        const double solidCoherence =
                            hasFluidMobility ? std::clamp(1.0 - inputs.fluidMobilityFactors[cellIndex], 0.0, 1.0) : 1.0;
                        const double updatedThermalThickness =
                            std::max(static_cast<double>(stateInOut.thermalLithosphereThicknessMeters[cellIndex]), 0.0);
                        updatedLithosphereThicknessMeters[cellIndex] = std::max(
                            inputs.lithosphereThicknessMeters[cellIndex], solidCoherence * updatedThermalThickness);
                    }
                });
            postCoolingInputs.lithosphereThicknessMeters = updatedLithosphereThicknessMeters;
        }
    }

    std::vector<double> localTrenchDrawdown;
    std::vector<double>& trenchDrawdown =
        (trenchFlexuralDrawdownMetersOut != nullptr) ? *trenchFlexuralDrawdownMetersOut : localTrenchDrawdown;
    std::vector<double> cellColdSlabThermalDeficitJoules;
    ConvergentSubductionSummary subductionSummary = applyConvergentSubductionAndArcMagmatism(
        surfaceGrid, lookup, postCoolingInputs, durationSeconds, stateInOut, &trenchDrawdown, workQueue,
        &cellColdSlabThermalDeficitJoules, &mapping);

    StratigraphicPetrologySummary petrologySummary = applyStratigraphicMetamorphismAndAnatexis(
        surfaceGrid, lookup, postCoolingInputs, durationSeconds, stateInOut, workQueue, &mapping);

    const CrustalChannelFlowSummary channelFlowSummary =
        solveImplicitCrustalChannelFlow(surfaceGrid, lookup, postCoolingInputs, durationSeconds, stateInOut, workQueue);

    // Keep Rayleigh-Taylor delaminated roots, thermal ablation, and net subducted-slab return strictly separate.
    petrologySummary.subductedCrustVolumeCubicMeters = subductionSummary.subductedCrustVolumeCubicMeters;
    petrologySummary.subductedCrustMassKilograms = subductionSummary.subductedCrustMassKilograms;
    petrologySummary.subductionMantleRecycledVolumeCubicMeters = subductionSummary.mantleRecycledVolumeCubicMeters;
    petrologySummary.subductionMantleRecycledMassKilograms = subductionSummary.mantleRecycledMassKilograms;
    petrologySummary.arcEmplacedCrustVolumeCubicMeters = subductionSummary.arcEmplacedVolumeCubicMeters;
    petrologySummary.arcEmplacedCrustMassKilograms = subductionSummary.arcEmplacedMassKilograms;
    petrologySummary.columnSubductionRecycledMasses = std::move(subductionSummary.columnSubductionRecycledMasses);
    petrologySummary.accretedRidgeBasaltVolumeCubicMeters = accretedRidgeBasaltVolumeCubicMeters;
    petrologySummary.accretedRidgeBasaltMassKilograms = accretedRidgeBasaltMassKilograms;
    petrologySummary.columnRidgeAccretedBasaltMassKilograms = std::move(columnRidgeAccretedBasaltMassKilograms);
    if (cellColdSlabThermalDeficitJoules.size() == cellCount) {
        petrologySummary.columnColdSlabThermalDeficitJoules =
            aggregateSurfaceCellQuantityToMantleColumns(mapping, cellColdSlabThermalDeficitJoules);
    }
    petrologySummary.channelFlowTransportedVolumeCubicMeters = channelFlowSummary.transportedCrustVolumeCubicMeters;
    petrologySummary.channelFlowAttemptedActiveStep = channelFlowSummary.attemptedActiveStep;
    petrologySummary.channelFlowKktSignViolationCount = channelFlowSummary.kktSignViolationCount;
    petrologySummary.channelFlowDonorClampSubstepCount = channelFlowSummary.donorClampSubstepCount;
    petrologySummary.channelFlowAiryOvershootSubstepCount = channelFlowSummary.airyOvershootSubstepCount;
    petrologySummary.channelFlowUnconvergedSubstepCount = channelFlowSummary.unconvergedSubstepCount;
    petrologySummary.maximumAdvectionVolumeConservationRelativeError = maximumAdvectionRelativeError;
    petrologySummary.activeSubductionTrenchCellCount = subductionSummary.activeTrenchCellCount;
    petrologySummary.activeVolcanicArcCellCount = subductionSummary.activeArcCellCount;
    petrologySummary.arcFluxFiftyPercentAreaFraction = subductionSummary.arcFluxFiftyPercentAreaFraction;
    petrologySummary.arcFluxNinetyPercentAreaFraction = subductionSummary.arcFluxNinetyPercentAreaFraction;

    std::vector<double> effectiveDynamicTopography(inputs.dynamicTopographyMeters.begin(),
                                                   inputs.dynamicTopographyMeters.end());
    if (effectiveDynamicTopography.size() == cellCount && trenchDrawdown.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            effectiveDynamicTopography[cellIndex] += trenchDrawdown[cellIndex];
        }
    }
    refreshCrustalAiryElevations(surfaceGrid, lookup, inputs.upperMantleDensityKilogramsPerCubicMeter,
                                 effectiveDynamicTopography, stateInOut, workQueue);
    return petrologySummary;
}

} // namespace derivean::simulation::crustalSurface
