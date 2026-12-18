#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalSurface {
namespace {

// Ballistic vacuum-plume condensation efficiency on cool (< condensation temperature) surfaces
// (Kargel et al. 1999, see docs/credits.md).
constexpr double localVolatileCondensationEfficiency = 0.015;

// Reads the authoritative effective outer radiating surface skin temperature [K].
// surfaceSkinTemperatureKelvin already incorporates decayed residual surfaceFluidHeatFluxWattsPerSquareMeter
// via refreshSurfaceSkinTemperaturesAndAggregateColumns; never add residual flux a second time.
[[nodiscard]] double readEffectiveSurfaceTemperatureKelvin(const CrustalSurfaceState& state,
                                                           std::uint32_t cellIndex) noexcept {
    return std::max(static_cast<double>(state.surfaceSkinTemperatureKelvin[cellIndex]), 1.0);
}

} // namespace

void accumulateExsolvedVolatileCondensation(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            double radiusSquaredSquareMeters,
                                            const SurfaceFluidPermeabilityDistribution& distribution,
                                            const SurfaceFluidSourceRecord& record,
                                            const CrustalSurfaceState& preCommitState,
                                            std::vector<PendingVolatileCondensationDeposit>& pendingDepositsOut) {
    if (record.condensableVolatileComponent == 0U || !(record.exsolvedVolatileVolumeCubicMeters > 0.0) ||
        !(record.volatileCondensationTemperatureKelvin > 0.0) || !(radiusSquaredSquareMeters > 0.0)) {
        return;
    }

    std::vector<std::uint32_t> receivingCells;
    std::vector<double> receivingWeights;
    double receivingWeightSum = 0.0;

    const auto accumulateReceiver = [&](std::uint32_t candidateCell, double weight) {
        if (!(weight > 0.0) || readEffectiveSurfaceTemperatureKelvin(preCommitState, candidateCell) >=
                                   record.volatileCondensationTemperatureKelvin) {
            return;
        }
        for (std::size_t slot = 0U; slot < receivingCells.size(); ++slot) {
            if (receivingCells[slot] == candidateCell) {
                receivingWeights[slot] += weight;
                receivingWeightSum += weight;
                return;
            }
        }
        receivingCells.push_back(candidateCell);
        receivingWeights.push_back(weight);
        receivingWeightSum += weight;
    };

    for (std::size_t slot = 0U; slot < distribution.sourceCells.size(); ++slot) {
        const std::uint32_t sourceCell = distribution.sourceCells[slot];
        const double sourceWeight = distribution.sourceWeights[slot];
        if (readEffectiveSurfaceTemperatureKelvin(preCommitState, sourceCell) <
            record.volatileCondensationTemperatureKelvin) {
            accumulateReceiver(sourceCell, sourceWeight);
        } else {
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[sourceCell];
            if (neighborCount > 0U) {
                const double neighborWeight = sourceWeight / static_cast<double>(neighborCount);
                for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                    accumulateReceiver(surfaceGrid.cellNeighborIndices[sourceCell][neighborSlot], neighborWeight);
                }
            }
        }
    }

    if (!(receivingWeightSum > 0.0)) {
        return;
    }

    const double condensedVolumeCubicMeters =
        record.exsolvedVolatileVolumeCubicMeters * localVolatileCondensationEfficiency;
    const std::uint8_t volatileKey =
        static_cast<std::uint8_t>(std::min<std::uint32_t>(record.condensableVolatileComponent, 255U));
    for (std::size_t slot = 0U; slot < receivingCells.size(); ++slot) {
        const std::uint32_t cellIndex = receivingCells[slot];
        const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        if (!(cellArea > 0.0)) {
            continue;
        }
        const double cellCondensedVolume = condensedVolumeCubicMeters * (receivingWeights[slot] / receivingWeightSum);
        if (cellCondensedVolume > 0.0) {
            pendingDepositsOut.push_back(PendingVolatileCondensationDeposit{
                .cellIndex = cellIndex,
                .volatileSpeciesKey = volatileKey,
                .sourceColumnIndex = record.mantleColumnIndex,
                .volumeCubicMeters = cellCondensedVolume,
            });
        }
    }
}

double commitAccumulatedVolatileCondensation(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                             double radiusSquaredSquareMeters,
                                             std::vector<PendingVolatileCondensationDeposit>& pendingDepositsInOut,
                                             CrustalSurfaceState& stateInOut, const SpeciesPropertyLookup* lookup) {
    if (pendingDepositsInOut.empty() || !(radiusSquaredSquareMeters > 0.0)) {
        return 0.0;
    }

    std::ranges::sort(pendingDepositsInOut, [](const PendingVolatileCondensationDeposit& left,
                                               const PendingVolatileCondensationDeposit& right) noexcept {
        if (left.cellIndex != right.cellIndex) {
            return left.cellIndex < right.cellIndex;
        }
        if (left.volatileSpeciesKey != right.volatileSpeciesKey) {
            return left.volatileSpeciesKey < right.volatileSpeciesKey;
        }
        if (left.sourceColumnIndex != right.sourceColumnIndex) {
            return left.sourceColumnIndex < right.sourceColumnIndex;
        }
        return left.volumeCubicMeters < right.volumeCubicMeters;
    });

    world::CompensatedSum totalCondensedVolume{};
    const bool trackProvenance =
        lookup != nullptr && isCrustalProvenanceActive(stateInOut.provenanceState, stateInOut.cellCount);
    const auto capSlotLookup = buildLayerMultiSpeciesSlotLookup(
        stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex], stateInOut.cellCount);
    std::vector<StratigraphyCellSpeciesUpdate> capUpdates;
    std::size_t cursor = 0U;
    while (cursor < pendingDepositsInOut.size()) {
        const std::uint32_t cellIndex = pendingDepositsInOut[cursor].cellIndex;
        std::size_t cellEnd = cursor + 1U;
        while (cellEnd < pendingDepositsInOut.size() && pendingDepositsInOut[cellEnd].cellIndex == cellIndex) {
            ++cellEnd;
        }
        const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        if (cellArea > 0.0) {
            std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> incomingContributions{};
            std::uint32_t contributionCount = 0U;
            double cellCondensedMassKilograms = 0.0;
            std::size_t speciesCursor = cursor;
            while (speciesCursor < cellEnd) {
                const std::uint8_t speciesKey = pendingDepositsInOut[speciesCursor].volatileSpeciesKey;
                world::CompensatedSum speciesVolumeSum{};
                while (speciesCursor < cellEnd &&
                       pendingDepositsInOut[speciesCursor].volatileSpeciesKey == speciesKey) {
                    world::accumulate(speciesVolumeSum, pendingDepositsInOut[speciesCursor].volumeCubicMeters);
                    ++speciesCursor;
                }
                const double speciesVolume = world::combined(speciesVolumeSum);
                if (speciesVolume > 0.0 && contributionCount < maximumIndexedSpeciesKey) {
                    incomingContributions[contributionCount++] = SpeciesThicknessContribution{
                        .speciesKey = speciesKey,
                        .thicknessMeters = speciesVolume / cellArea,
                    };
                    if (trackProvenance) {
                        cellCondensedMassKilograms += speciesVolume * speciesReferenceDensity(*lookup, speciesKey);
                    }
                    world::accumulate(totalCondensedVolume, speciesVolume);
                }
            }
            if (contributionCount > 0U) {
                const double existingCap = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellIndex]), 0.0);
                const std::uint32_t existingSlot =
                    capSlotLookup.empty() ? invalidStratigraphyInventorySlot : capSlotLookup[cellIndex];
                mixLayerMultiSpeciesCompositionIntoBuffer(
                    stateInOut, surfaceCapLayerIndex, cellIndex, existingCap,
                    std::span<const SpeciesThicknessContribution>(incomingContributions.data(), contributionCount),
                    capUpdates, existingSlot, true);
                if (trackProvenance && cellCondensedMassKilograms > 0.0) {
                    injectMantleExtractionProvenance(stateInOut.provenanceState, provenanceSurfaceCapReservoirIndex,
                                                     cellIndex, cellCondensedMassKilograms,
                                                     stateInOut.provenanceState.currentElapsedSeconds, true);
                }
            }
        }
        cursor = cellEnd;
    }
    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex], capUpdates);
    return world::combined(totalCondensedVolume);
}

} // namespace derivean::simulation::crustalSurface
