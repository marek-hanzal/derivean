// Cohesive parallel 2nd-order TVD MUSCL-Hancock stratigraphic & damage advection driver (662 lines):
// precomputes substep-invariant Voronoi Green-Gauss gradient weights and oriented edge stencils once per step, runs
// Van Leer (1979) / Darwish & Moukalled (2003) positivity-preserving conservative multi-species gather and strictly
// bounded [0, 1] inherited plastic-damage transport (1T == NT), and orchestrates convergent subduction + offset arcs,
// petrology, and implicit ductile channel flow.
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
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

double advectLayerSlopeLimitedGather(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                     std::size_t edgeCount, std::uint32_t layerIndex, CrustalSurfaceState& stateInOut,
                                     LayerAdvectionScratch& scratch, core::WorkQueue* workQueue) {
    captureStratigraphyLayerSnapshot(stateInOut, layerIndex, scratch.snapshot, workQueue);
    const auto& priorThickness = scratch.snapshot.priorThicknessMeters;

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

// Strictly bounded 2nd-order TVD MUSCL-Hancock intensive transport of inherited brittle plate damage (Bercovici &
// Ricard 2014; Van Leer 1979): fossil sutures, rifts, and impact-fracture spokes travel rigidly with moving plates,
// stay strictly within [0, 1] under arbitrary flow divergence, and are 1T == NT bitwise deterministic.
void advectPlasticDamageSlopeLimitedGather(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                                           std::size_t edgeCount, std::vector<float>& plasticDamageInOut,
                                           LayerAdvectionScratch& scratch, core::WorkQueue* workQueue) {
    std::vector<float> priorDamage = plasticDamageInOut;
    scratch.gradientEastPerMeter.resize(cellCount);
    scratch.gradientNorthPerMeter.resize(cellCount);
    scratch.requestedEdgeVolumesCubicMeters.resize(edgeCount);
    scratch.donorOutflowScales.resize(cellCount);
    scratch.scaledOutflowVolumesCubicMeters.resize(cellCount);

    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellDamage = std::clamp(static_cast<double>(priorDamage[cellIndex]), 0.0, 1.0);
                const std::uint8_t neighborCount = stencil.gradientNeighborCounts[cellIndex];
                const GradientNeighborTerm* terms =
                    stencil.gradientNeighborTerms.data() + cellIndex * maximumAdvectionNeighborsPerCell;
                double gradientEast = 0.0;
                double gradientNorth = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double neighborDamage =
                        std::clamp(static_cast<double>(priorDamage[terms[slot].neighborCellIndex]), 0.0, 1.0);
                    const double difference = neighborDamage - cellDamage;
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
                const double donorDamage = std::clamp(static_cast<double>(priorDamage[donor]), 0.0, 1.0);
                const double receiverDamage = std::clamp(static_cast<double>(priorDamage[receiver]), 0.0, 1.0);
                const double downwindJump = receiverDamage - donorDamage;
                const double centeredJump =
                    scratch.gradientEastPerMeter[donor] * stencil.edgeDonorToReceiverEastMeters[edgeIndex] +
                    scratch.gradientNorthPerMeter[donor] * stencil.edgeDonorToReceiverNorthMeters[edgeIndex];
                const double upwindJump = 2.0 * centeredJump - downwindJump;
                double limitedHalfSlope = 0.0;
                if (upwindJump * downwindJump > 0.0) {
                    limitedHalfSlope = (upwindJump * downwindJump) / (upwindJump + downwindJump);
                }
                const double minimumPairDamage = std::min(donorDamage, receiverDamage);
                const double maximumPairDamage = std::max(donorDamage, receiverDamage);
                const double reconstructedDamage =
                    std::clamp(donorDamage + stencil.edgeCharacteristicFactors[edgeIndex] * limitedHalfSlope,
                               minimumPairDamage, maximumPairDamage);
                scratch.requestedEdgeVolumesCubicMeters[edgeIndex] = reconstructedDamage;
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
                const double cellDamage = std::clamp(static_cast<double>(priorDamage[cellIndex]), 0.0, 1.0);
                double weightedDamageSum = retainedArea * cellDamage;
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
                        weightedDamageSum += incomingArea * scratch.requestedEdgeVolumesCubicMeters[edgeIndex];
                        totalWeightArea += incomingArea;
                    }
                }
                // Under divergence (totalWeightArea < cellArea), newly accreted off-axis oceanic lithosphere dilutes
                // low-level smeared damage with intact cooling rock (offAxisFreshFactor = max(0, 1 - 2 * D)), while
                // active axial rifts and mature fault zones (D >= 0.5) retain full axial weakness without dilution
                // (Buck 2004; Bercovici & Ricard 2014). Under rigid motion, pure shear, and convergence
                // (totalWeightArea >= cellArea), inherited sutures advect strictly within [0, 1].
                const double offAxisFreshFactor = std::max(0.0, 1.0 - 2.0 * cellDamage);
                const double normalizationArea =
                    totalWeightArea + offAxisFreshFactor * std::max(0.0, cellArea - totalWeightArea);
                if (normalizationArea > 0.0) {
                    plasticDamageInOut[cellIndex] =
                        static_cast<float>(std::clamp(weightedDamageSum / normalizationArea, 0.0, 1.0));
                }
            }
        });
}

} // namespace

StratigraphicPetrologySummary evolveCrustalStratigraphy(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, const CrustalSurfaceConfiguration& configuration,
    CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue, std::vector<double>* trenchFlexuralDrawdownMetersOut) {
    (void)depositNewlyDifferentiatedColumnCrust(surfaceGrid, mapping, inputs, stateInOut, workQueue);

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
                const double substepError = advectLayerSlopeLimitedGather(
                    advectionStencil, cellCount, edgeCount, layerIndex, stateInOut, advectionScratch, workQueue);
                maximumAdvectionRelativeError = std::max(maximumAdvectionRelativeError, substepError);
            }
        }
        if (stateInOut.plasticDamage.size() == cellCount &&
            std::ranges::any_of(stateInOut.plasticDamage, [](float damage) noexcept {
                return damage > 0.0F;
            })) {
            for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
                advectPlasticDamageSlopeLimitedGather(advectionStencil, cellCount, edgeCount, stateInOut.plasticDamage,
                                                      advectionScratch, workQueue);
            }
        }
    }

    std::vector<double> localTrenchDrawdown;
    std::vector<double>& trenchDrawdown =
        (trenchFlexuralDrawdownMetersOut != nullptr) ? *trenchFlexuralDrawdownMetersOut : localTrenchDrawdown;
    const ConvergentSubductionSummary subductionSummary = applyConvergentSubductionAndArcMagmatism(
        surfaceGrid, lookup, inputs, durationSeconds, stateInOut, &trenchDrawdown, workQueue);

    StratigraphicPetrologySummary petrologySummary =
        applyStratigraphicMetamorphismAndAnatexis(surfaceGrid, lookup, inputs, durationSeconds, stateInOut, workQueue);

    const CrustalChannelFlowSummary channelFlowSummary =
        solveImplicitCrustalChannelFlow(surfaceGrid, lookup, inputs, durationSeconds, stateInOut, workQueue);

    petrologySummary.delaminatedCrustVolumeCubicMeters += subductionSummary.mantleRecycledVolumeCubicMeters;
    petrologySummary.delaminatedCrustMassKilograms += subductionSummary.mantleRecycledMassKilograms;
    petrologySummary.subductedCrustVolumeCubicMeters = subductionSummary.subductedCrustVolumeCubicMeters;
    petrologySummary.subductedCrustMassKilograms = subductionSummary.subductedCrustMassKilograms;
    petrologySummary.arcEmplacedCrustVolumeCubicMeters = subductionSummary.arcEmplacedVolumeCubicMeters;
    petrologySummary.arcEmplacedCrustMassKilograms = subductionSummary.arcEmplacedMassKilograms;
    petrologySummary.channelFlowTransportedVolumeCubicMeters = channelFlowSummary.transportedCrustVolumeCubicMeters;
    petrologySummary.maximumAdvectionVolumeConservationRelativeError = maximumAdvectionRelativeError;
    petrologySummary.activeSubductionTrenchCellCount = subductionSummary.activeTrenchCellCount;
    petrologySummary.activeVolcanicArcCellCount = subductionSummary.activeArcCellCount;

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
