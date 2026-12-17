// Cohesive parallel upwind 2D stratigraphic advection & crustal evolution driver (~370 lines): precomputes
// substep-invariant incoming advection stencils once per step, runs fixed-chunk conservative multi-species gather
// (1T == NT), and orchestrates convergent subduction + offset arcs, petrology, and implicit ductile channel flow.
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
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

constexpr std::size_t maximumAdvectionNeighborsPerCell = 6U;

struct IncomingAdvectionNeighbor {
    std::uint32_t donorCellIndex = 0U;
    double scaledFluxLengthSeconds = 0.0;
};

struct PrecomputedAdvectionStencil {
    std::vector<double> cellAreaSquareMeters;
    std::vector<double> inverseCellAreaPerSquareMeter;
    std::vector<double> cellOutflowFluxLengthSeconds;
    std::vector<std::uint8_t> incomingCounts;
    std::vector<IncomingAdvectionNeighbor> incomingNeighbors;
};

struct LayerAdvectionScratch {
    StratigraphyLayerSnapshot snapshot;
    std::vector<StratigraphyChunkInventory> chunkInventories;
};

PrecomputedAdvectionStencil buildPrecomputedAdvectionStencil(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                             double planetRadiusMeters,
                                                             std::span<const double> edgeNormalSpeedsMetersPerSecond,
                                                             double substepDurationSeconds,
                                                             core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    PrecomputedAdvectionStencil stencil{
        .cellAreaSquareMeters = std::vector<double>(cellCount, 0.0),
        .inverseCellAreaPerSquareMeter = std::vector<double>(cellCount, 0.0),
        .cellOutflowFluxLengthSeconds = std::vector<double>(cellCount, 0.0),
        .incomingCounts = std::vector<std::uint8_t>(cellCount, 0U),
        .incomingNeighbors = std::vector<IncomingAdvectionNeighbor>(static_cast<std::size_t>(cellCount) *
                                                                    maximumAdvectionNeighborsPerCell),
    };
    std::vector<double> cellOutflowScales(cellCount, 1.0);

    // Pass 1 (once per step, reused across all 3 layers x N substeps): compute scale factors & total outflow flux.
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                stencil.cellAreaSquareMeters[cellIndex] = cellArea;
                stencil.inverseCellAreaPerSquareMeter[cellIndex] = cellArea > 0.0 ? (1.0 / cellArea) : 0.0;
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
                double requestedFluxLength = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                    const double outwardSpeed = edgeSign * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                    if (outwardSpeed > 0.0) {
                        const double edgeLength = planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
                        requestedFluxLength += outwardSpeed * edgeLength * substepDurationSeconds;
                    }
                }
                const double scale = (requestedFluxLength > 0.9 * cellArea && requestedFluxLength > 0.0)
                                         ? ((0.9 * cellArea) / requestedFluxLength)
                                         : 1.0;
                cellOutflowScales[cellIndex] = scale;
                stencil.cellOutflowFluxLengthSeconds[cellIndex] = scale * requestedFluxLength;
            }
        });

    // Pass 2 (once per step): pack compact incoming neighbor table in canonical Voronoi slot order.
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto cellId = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellId];
                const std::size_t baseSlot = cellIndex * maximumAdvectionNeighborsPerCell;
                std::uint8_t incomingCount = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellId][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellId][slot]);
                    const double outwardSpeed = edgeSign * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                    if (!(outwardSpeed < 0.0)) {
                        continue;
                    }
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t donorCell =
                        (edge.firstCellIndex == cellId) ? edge.secondCellIndex : edge.firstCellIndex;
                    const double edgeLength = planetRadiusMeters * edge.edgeArcRadians;
                    const double scaledFlux =
                        cellOutflowScales[donorCell] * (-outwardSpeed) * edgeLength * substepDurationSeconds;
                    if (scaledFlux > 0.0 && incomingCount < maximumAdvectionNeighborsPerCell) {
                        stencil.incomingNeighbors[baseSlot + incomingCount] = IncomingAdvectionNeighbor{
                            .donorCellIndex = donorCell,
                            .scaledFluxLengthSeconds = scaledFlux,
                        };
                        ++incomingCount;
                    }
                }
                stencil.incomingCounts[cellId] = incomingCount;
            }
        });
    return stencil;
}

void advectLayerUpwindGather(const PrecomputedAdvectionStencil& stencil, std::uint32_t cellCount,
                             std::uint32_t layerIndex, CrustalSurfaceState& stateInOut, LayerAdvectionScratch& scratch,
                             core::WorkQueue* workQueue) {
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

    // Parallel per-cell conservative multi-species gather using precomputed sequential L2 stencil (1T == NT bitwise).
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) {
            auto& localChunk = scratch.chunkInventories[chunkIndex];
            std::array<double, maximumIndexedSpeciesKey> speciesThicknessByKey{};

            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto currentCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint32_t priorSlot = scratch.snapshot.priorInventorySlots.empty()
                                                    ? invalidStratigraphyInventorySlot
                                                    : scratch.snapshot.priorInventorySlots[currentCell];
                const auto preservePriorInventoryEntry = [&]() {
                    if (priorSlot != invalidStratigraphyInventorySlot &&
                        priorSlot + 1U < scratch.snapshot.priorInventory.entryOffsets.size()) {
                        const std::uint32_t beginOffset = scratch.snapshot.priorInventory.entryOffsets[priorSlot];
                        const std::uint32_t endOffset = scratch.snapshot.priorInventory.entryOffsets[priorSlot + 1U];
                        if (endOffset > beginOffset) {
                            localChunk.cellIndices.push_back(currentCell);
                            localChunk.entryCounts.push_back(endOffset - beginOffset);
                            localChunk.speciesEntries.insert(
                                localChunk.speciesEntries.end(),
                                scratch.snapshot.priorInventory.speciesEntries.begin() + beginOffset,
                                scratch.snapshot.priorInventory.speciesEntries.begin() + endOffset);
                        }
                    }
                };

                const double inverseCellArea = stencil.inverseCellAreaPerSquareMeter[currentCell];
                if (!(inverseCellArea > 0.0)) {
                    preservePriorInventoryEntry();
                    continue;
                }
                const double priorCellThickness = std::max(static_cast<double>(priorThickness[currentCell]), 0.0);
                const double outflowVolume =
                    priorCellThickness > 0.0 ? (stencil.cellOutflowFluxLengthSeconds[currentCell] * priorCellThickness)
                                             : 0.0;
                const double retainedThickness = std::max(0.0, priorCellThickness - outflowVolume * inverseCellArea);
                std::uint32_t activeSpeciesMask = 0U;
                bool hasAnyIncoming = false;
                if (retainedThickness > 0.0) {
                    accumulateSnapshotLayerSpecies(scratch.snapshot, currentCell, priorCellThickness, retainedThickness,
                                                   speciesThicknessByKey, activeSpeciesMask);
                }

                const std::uint8_t incomingCount = stencil.incomingCounts[currentCell];
                const IncomingAdvectionNeighbor* incoming =
                    stencil.incomingNeighbors.data() + cellIndex * maximumAdvectionNeighborsPerCell;
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t donorCell = incoming[slot].donorCellIndex;
                    const double donorThickness = std::max(static_cast<double>(priorThickness[donorCell]), 0.0);
                    if (!(donorThickness > 0.0)) {
                        continue;
                    }
                    const double incomingThickness =
                        (incoming[slot].scaledFluxLengthSeconds * donorThickness) * inverseCellArea;
                    if (incomingThickness > 0.0) {
                        hasAnyIncoming = true;
                        accumulateSnapshotLayerSpecies(scratch.snapshot, donorCell, donorThickness, incomingThickness,
                                                       speciesThicknessByKey, activeSpeciesMask);
                    }
                }

                if (!hasAnyIncoming && !(outflowVolume > 0.0)) {
                    preservePriorInventoryEntry();
                    continue;
                }

                commitActiveSpeciesMaskToChunk(stateInOut, layerIndex, currentCell, speciesThicknessByKey,
                                               activeSpeciesMask, localChunk);
            }
        });

    assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[layerIndex], scratch.chunkInventories,
                                         workQueue);
}

} // namespace

StratigraphicPetrologySummary evolveCrustalStratigraphy(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, const CrustalSurfaceConfiguration& configuration,
    CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue, std::vector<double>* trenchFlexuralDrawdownMetersOut) {
    (void)depositNewlyDifferentiatedColumnCrust(surfaceGrid, mapping, inputs, stateInOut);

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
                advectLayerUpwindGather(advectionStencil, cellCount, layerIndex, stateInOut, advectionScratch,
                                        workQueue);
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
