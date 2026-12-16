// Cohesive parallel upwind 2D stratigraphic advection driver (~420 lines): precomputes substep-invariant
// incoming advection stencils once per step and performs fixed-chunk conservative multi-species gather (1T == NT).
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>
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
    std::vector<float> priorThickness;
    std::vector<std::uint8_t> priorPrimary;
    std::vector<std::uint8_t> priorSecondary;
    std::vector<std::uint8_t> priorSecondaryFraction;
    StratigraphyLayerMultiSpeciesInventory priorInventory;
    std::vector<std::uint32_t> priorInventorySlots;
    std::vector<StratigraphyChunkInventory> chunkInventories;
};

void accumulatePriorCellSpecies(const LayerAdvectionScratch& scratch, std::uint32_t sourceCellIndex,
                                double totalSourceThickness, double transferredThickness,
                                std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
                                std::uint32_t& activeSpeciesMaskInOut) noexcept {
    if (!(totalSourceThickness > 0.0) || !(transferredThickness > 0.0)) {
        return;
    }
    const auto addSpecies = [&](std::uint8_t key, double amount) noexcept {
        const std::uint32_t bit = std::uint32_t{1U} << key;
        if ((activeSpeciesMaskInOut & bit) == 0U) {
            activeSpeciesMaskInOut |= bit;
            speciesThicknessByKey[key] = amount;
        } else {
            speciesThicknessByKey[key] += amount;
        }
    };
    const std::uint32_t slot = scratch.priorInventorySlots.empty() ? invalidStratigraphyInventorySlot
                                                                   : scratch.priorInventorySlots[sourceCellIndex];
    if (slot != invalidStratigraphyInventorySlot && slot + 1U < scratch.priorInventory.entryOffsets.size()) {
        const std::uint32_t beginOffset = scratch.priorInventory.entryOffsets[slot];
        const std::uint32_t endOffset = scratch.priorInventory.entryOffsets[slot + 1U];
        double inventorySum = 0.0;
        for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
            const auto& entry = scratch.priorInventory.speciesEntries[entryIndex];
            if (entry.speciesKey > 0U && entry.speciesKey < maximumIndexedSpeciesKey && entry.thicknessMeters > 0.0F) {
                inventorySum += static_cast<double>(entry.thicknessMeters);
            }
        }
        if (inventorySum > 0.0) {
            const double scale = transferredThickness / inventorySum;
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = scratch.priorInventory.speciesEntries[entryIndex];
                if (entry.speciesKey > 0U && entry.speciesKey < maximumIndexedSpeciesKey &&
                    entry.thicknessMeters > 0.0F) {
                    addSpecies(entry.speciesKey, static_cast<double>(entry.thicknessMeters) * scale);
                }
            }
            return;
        }
    }

    const std::uint8_t primaryKey = scratch.priorPrimary[sourceCellIndex];
    const std::uint8_t secondaryKey = scratch.priorSecondary[sourceCellIndex];
    const double secondaryFraction = static_cast<double>(scratch.priorSecondaryFraction[sourceCellIndex]) / 255.0;
    if (secondaryKey > 0U && secondaryKey < maximumIndexedSpeciesKey && secondaryKey != primaryKey &&
        secondaryFraction > 0.0) {
        if (primaryKey > 0U && primaryKey < maximumIndexedSpeciesKey) {
            addSpecies(primaryKey, transferredThickness * (1.0 - secondaryFraction));
        }
        addSpecies(secondaryKey, transferredThickness * secondaryFraction);
    } else if (primaryKey > 0U && primaryKey < maximumIndexedSpeciesKey) {
        addSpecies(primaryKey, transferredThickness);
    }
}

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
    scratch.priorThickness.resize(cellCount);
    scratch.priorPrimary.resize(cellCount);
    scratch.priorSecondary.resize(cellCount);
    scratch.priorSecondaryFraction.resize(cellCount);
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            const std::size_t spanCount = endCell - beginCell;
            std::memcpy(scratch.priorThickness.data() + beginCell,
                        stateInOut.layerThicknessMeters[layerIndex].data() + beginCell, spanCount * sizeof(float));
            std::memcpy(scratch.priorPrimary.data() + beginCell,
                        stateInOut.layerPrimarySpeciesKeys[layerIndex].data() + beginCell,
                        spanCount * sizeof(std::uint8_t));
            std::memcpy(scratch.priorSecondary.data() + beginCell,
                        stateInOut.layerSecondarySpeciesKeys[layerIndex].data() + beginCell,
                        spanCount * sizeof(std::uint8_t));
            std::memcpy(scratch.priorSecondaryFraction.data() + beginCell,
                        stateInOut.layerSecondaryFractionBytes[layerIndex].data() + beginCell,
                        spanCount * sizeof(std::uint8_t));
        });
    std::swap(scratch.priorInventory, stateInOut.layerMultiSpeciesInventories[layerIndex]);
    populateLayerMultiSpeciesSlotLookup(scratch.priorInventory, cellCount, scratch.priorInventorySlots, workQueue);
    const auto& priorThickness = scratch.priorThickness;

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
            std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> resolvedSpecies{};

            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const auto cellId = static_cast<std::uint32_t>(cellIndex);
                const std::uint32_t priorSlot = scratch.priorInventorySlots.empty()
                                                    ? invalidStratigraphyInventorySlot
                                                    : scratch.priorInventorySlots[cellId];
                const auto preservePriorInventoryEntry = [&]() {
                    if (priorSlot != invalidStratigraphyInventorySlot &&
                        priorSlot + 1U < scratch.priorInventory.entryOffsets.size()) {
                        const std::uint32_t beginOffset = scratch.priorInventory.entryOffsets[priorSlot];
                        const std::uint32_t endOffset = scratch.priorInventory.entryOffsets[priorSlot + 1U];
                        if (endOffset > beginOffset) {
                            localChunk.cellIndices.push_back(cellId);
                            localChunk.entryCounts.push_back(endOffset - beginOffset);
                            localChunk.speciesEntries.insert(localChunk.speciesEntries.end(),
                                                             scratch.priorInventory.speciesEntries.begin() +
                                                                 beginOffset,
                                                             scratch.priorInventory.speciesEntries.begin() + endOffset);
                        }
                    }
                };

                const double inverseCellArea = stencil.inverseCellAreaPerSquareMeter[cellId];
                if (!(inverseCellArea > 0.0)) {
                    preservePriorInventoryEntry();
                    continue;
                }
                const double priorCellThickness = std::max(static_cast<double>(priorThickness[cellId]), 0.0);
                const double outflowVolume = priorCellThickness > 0.0
                                                 ? (stencil.cellOutflowFluxLengthSeconds[cellId] * priorCellThickness)
                                                 : 0.0;
                const double retainedThickness = std::max(0.0, priorCellThickness - outflowVolume * inverseCellArea);
                std::uint32_t activeSpeciesMask = 0U;
                bool hasAnyIncoming = false;
                if (retainedThickness > 0.0) {
                    accumulatePriorCellSpecies(scratch, cellId, priorCellThickness, retainedThickness,
                                               speciesThicknessByKey, activeSpeciesMask);
                }

                const std::uint8_t incomingCount = stencil.incomingCounts[cellId];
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
                        accumulatePriorCellSpecies(scratch, donorCell, donorThickness, incomingThickness,
                                                   speciesThicknessByKey, activeSpeciesMask);
                    }
                }

                if (!hasAnyIncoming && !(outflowVolume > 0.0)) {
                    preservePriorInventoryEntry();
                    continue;
                }

                std::uint32_t speciesCount = 0U;
                std::uint32_t remainingMask = activeSpeciesMask;
                while (remainingMask != 0U) {
                    const auto speciesKey = static_cast<std::uint32_t>(std::countr_zero(remainingMask));
                    remainingMask &= remainingMask - 1U;
                    if (speciesKey > 0U && speciesThicknessByKey[speciesKey] > 0.0) {
                        resolvedSpecies[speciesCount++] = SpeciesThicknessContribution{
                            .speciesKey = static_cast<std::uint8_t>(speciesKey),
                            .thicknessMeters = speciesThicknessByKey[speciesKey],
                        };
                    }
                }
                commitSortedUniqueLayerSpeciesToChunk(
                    stateInOut, layerIndex, cellId,
                    std::span<const SpeciesThicknessContribution>(resolvedSpecies.data(), speciesCount), localChunk);
            }
        });

    assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[layerIndex], scratch.chunkInventories,
                                         workQueue);
}

} // namespace

StratigraphicPetrologySummary evolveCrustalStratigraphy(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                        const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                                                        const SpeciesPropertyLookup& lookup,
                                                        const StratigraphyEvolutionInputs& inputs,
                                                        double durationSeconds,
                                                        const CrustalSurfaceConfiguration& configuration,
                                                        CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue) {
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

    const StratigraphicPetrologySummary petrologySummary =
        applyStratigraphicMetamorphismAndAnatexis(surfaceGrid, lookup, inputs, durationSeconds, stateInOut, workQueue);
    refreshCrustalAiryElevations(surfaceGrid, lookup, inputs.upperMantleDensityKilogramsPerCubicMeter,
                                 inputs.dynamicTopographyMeters, stateInOut, workQueue);
    return petrologySummary;
}

} // namespace derivean::simulation::crustalSurface
