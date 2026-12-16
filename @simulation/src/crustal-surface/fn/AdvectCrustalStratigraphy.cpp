// Cohesive parallel upwind 2D stratigraphic advection driver (~260 lines): fixed-chunk parallel outflow limiting
// and multi-species conservative neighbor gather preserving full species inventories with 1T == NT bitwise parity.
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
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

struct LayerAdvectionScratch {
    std::vector<double> cellOutflowScales;
    std::vector<float> priorThickness;
    std::vector<std::uint8_t> priorPrimary;
    std::vector<std::uint8_t> priorSecondary;
    std::vector<std::uint8_t> priorSecondaryFraction;
    StratigraphyLayerMultiSpeciesInventory priorInventory;
    std::vector<std::uint32_t> priorInventorySlots;
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkUpdates;
};

void accumulatePriorCellSpecies(const LayerAdvectionScratch& scratch, std::uint32_t sourceCellIndex,
                                double totalSourceThickness, double transferredThickness,
                                std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey) noexcept {
    if (!(totalSourceThickness > 0.0) || !(transferredThickness > 0.0)) {
        return;
    }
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
                    speciesThicknessByKey[entry.speciesKey] += static_cast<double>(entry.thicknessMeters) * scale;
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
            speciesThicknessByKey[primaryKey] += transferredThickness * (1.0 - secondaryFraction);
        }
        speciesThicknessByKey[secondaryKey] += transferredThickness * secondaryFraction;
    } else if (primaryKey > 0U && primaryKey < maximumIndexedSpeciesKey) {
        speciesThicknessByKey[primaryKey] += transferredThickness;
    }
}

void advectLayerUpwindGather(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
                             std::span<const double> edgeNormalSpeedsMetersPerSecond, double substepDurationSeconds,
                             std::uint32_t layerIndex, CrustalSurfaceState& stateInOut, LayerAdvectionScratch& scratch,
                             core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;

    scratch.priorThickness.assign(stateInOut.layerThicknessMeters[layerIndex].begin(),
                                  stateInOut.layerThicknessMeters[layerIndex].end());
    scratch.priorPrimary.assign(stateInOut.layerPrimarySpeciesKeys[layerIndex].begin(),
                                stateInOut.layerPrimarySpeciesKeys[layerIndex].end());
    scratch.priorSecondary.assign(stateInOut.layerSecondarySpeciesKeys[layerIndex].begin(),
                                  stateInOut.layerSecondarySpeciesKeys[layerIndex].end());
    scratch.priorSecondaryFraction.assign(stateInOut.layerSecondaryFractionBytes[layerIndex].begin(),
                                          stateInOut.layerSecondaryFractionBytes[layerIndex].end());
    scratch.priorInventory = stateInOut.layerMultiSpeciesInventories[layerIndex];
    scratch.priorInventorySlots = buildLayerMultiSpeciesSlotLookup(scratch.priorInventory, cellCount);
    const auto& priorThickness = scratch.priorThickness;
    auto& cellOutflowScalesScratch = scratch.cellOutflowScales;

    cellOutflowScalesScratch.resize(cellCount);
    // Pass 1: Parallel per-cell outflow scale computation (strictly deterministic, zero scatter races).
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double thickness = std::max(static_cast<double>(priorThickness[cellIndex]), 0.0);
                if (!(thickness > 0.0)) {
                    cellOutflowScalesScratch[cellIndex] = 1.0;
                    continue;
                }
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
                double requestedOutflow = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
                    const double outwardSpeed = edgeSign * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                    if (outwardSpeed > 0.0) {
                        const double edgeLength = planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
                        requestedOutflow += outwardSpeed * edgeLength * substepDurationSeconds * thickness;
                    }
                }
                const double cellVolume = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex] * thickness;
                cellOutflowScalesScratch[cellIndex] = (requestedOutflow > 0.9 * cellVolume && requestedOutflow > 0.0)
                                                          ? ((0.9 * cellVolume) / requestedOutflow)
                                                          : 1.0;
            }
        });

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + stratigraphyChunkSize - 1U) / stratigraphyChunkSize);
    scratch.chunkUpdates.resize(chunkCount);
    for (auto& updates : scratch.chunkUpdates) {
        updates.clear();
    }

    // Pass 2: Parallel per-cell conservative multi-species gather in fixed incident-edge order (1T == NT bitwise).
    dispatchStratigraphyChunks(
        cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t beginCell, std::size_t endCell) {
            auto& localUpdates = scratch.chunkUpdates[chunkIndex];
            std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> resolvedSpecies{};

            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                if (!(cellArea > 0.0)) {
                    continue;
                }
                const auto cellId = static_cast<std::uint32_t>(cellIndex);
                const double priorCellThickness = std::max(static_cast<double>(priorThickness[cellId]), 0.0);
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellId];
                double outflowVolume = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellId][slot];
                    const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellId][slot]);
                    const double outwardSpeed = edgeSign * edgeNormalSpeedsMetersPerSecond[edgeIndex];
                    if (outwardSpeed > 0.0 && priorCellThickness > 0.0) {
                        const double edgeLength = planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
                        outflowVolume += cellOutflowScalesScratch[cellId] * outwardSpeed * edgeLength *
                                         substepDurationSeconds * priorCellThickness;
                    }
                }

                const double retainedThickness = std::max(0.0, priorCellThickness - outflowVolume / cellArea);
                std::array<double, maximumIndexedSpeciesKey> speciesThicknessByKey{};
                bool hasAnyIncoming = false;
                if (retainedThickness > 0.0) {
                    accumulatePriorCellSpecies(scratch, cellId, priorCellThickness, retainedThickness,
                                               speciesThicknessByKey);
                }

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
                    const double donorThickness = std::max(static_cast<double>(priorThickness[donorCell]), 0.0);
                    if (!(donorThickness > 0.0)) {
                        continue;
                    }
                    const double edgeLength = planetRadiusMeters * edge.edgeArcRadians;
                    const double incomingVolume = cellOutflowScalesScratch[donorCell] * (-outwardSpeed) * edgeLength *
                                                  substepDurationSeconds * donorThickness;
                    const double incomingThickness = incomingVolume / cellArea;
                    if (incomingThickness > 0.0) {
                        hasAnyIncoming = true;
                        accumulatePriorCellSpecies(scratch, donorCell, donorThickness, incomingThickness,
                                                   speciesThicknessByKey);
                    }
                }

                const bool previouslyInInventory =
                    !scratch.priorInventorySlots.empty() &&
                    scratch.priorInventorySlots[cellId] != invalidStratigraphyInventorySlot;
                if (!hasAnyIncoming && !(outflowVolume > 0.0)) {
                    continue;
                }

                std::uint32_t speciesCount = 0U;
                for (std::uint32_t speciesKey = 1U; speciesKey < maximumIndexedSpeciesKey; ++speciesKey) {
                    if (speciesThicknessByKey[speciesKey] > 0.0) {
                        resolvedSpecies[speciesCount++] = SpeciesThicknessContribution{
                            .speciesKey = static_cast<std::uint8_t>(speciesKey),
                            .thicknessMeters = speciesThicknessByKey[speciesKey],
                        };
                    }
                }
                commitLayerSpeciesComposition(
                    stateInOut, layerIndex, cellId,
                    std::span<const SpeciesThicknessContribution>(resolvedSpecies.data(), speciesCount), localUpdates,
                    previouslyInInventory);
            }
        });

    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[layerIndex], scratch.chunkUpdates);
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
                advectLayerUpwindGather(surfaceGrid, planetRadiusMeters, edgeNormalSpeeds, substepDurationSeconds,
                                        layerIndex, stateInOut, advectionScratch, workQueue);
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
