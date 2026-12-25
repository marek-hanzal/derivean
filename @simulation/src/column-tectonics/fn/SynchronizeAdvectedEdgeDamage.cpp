#include "column-tectonics/fn/SynchronizeAdvectedEdgeDamage.hpp"

#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void synchronizeAdvectedEdgeDamage(const planetColumns::PlanetColumns& columns,
                                   const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                   std::size_t edgeChunkSize, std::size_t edgeChunkCount,
                                   ColumnTectonicsStepScratch& scratch, ColumnTectonicsStepSummary& summary,
                                   core::WorkQueue* workQueue) {
    const std::size_t edgeCount = columns.edgeCount();
    const auto* edgeEndpointsPointer = compactGeometry.edgeEndpoints.data();
    const double* previousDamagePointer = scratch.previousBrittleDamage.size() == columns.brittleDamage.size()
                                              ? scratch.previousBrittleDamage.data()
                                              : nullptr;
    auto& chunkNewlyFractured = scratch.chunkNewlyFractured;
    auto& chunkActiveDamaged = scratch.chunkActiveDamaged;
    auto& chunkMaximumDamage = scratch.chunkMaximumDamage;

    // Summarize derived geometric-mean pair edge damage from advected cell-centered brittleDamage and count edges
    // crossing the 0.50 fracture threshold during this subcycle without storing any per-edge array on PlanetColumns.
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            std::uint32_t localNewCount = 0U;
            std::uint32_t localActiveCount = 0U;
            double localMaximumDamage = 0.0;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto endpoints = edgeEndpointsPointer[edgeIndex];
                const double advectedPairDamage = planetColumns::evaluatePairEdgeDamage(
                    columns.brittleDamage[endpoints.firstCellIndex], columns.brittleDamage[endpoints.secondCellIndex]);
                if (advectedPairDamage > 0.0) {
                    localMaximumDamage = std::max(localMaximumDamage, advectedPairDamage);
                    if (advectedPairDamage >= 0.10) {
                        ++localActiveCount;
                    }
                    if (advectedPairDamage >= 0.50) {
                        const double previousPairDamage = previousDamagePointer != nullptr
                                                              ? planetColumns::evaluatePairEdgeDamage(
                                                                    previousDamagePointer[endpoints.firstCellIndex],
                                                                    previousDamagePointer[endpoints.secondCellIndex])
                                                              : 0.0;
                        if (previousPairDamage < 0.50) {
                            ++localNewCount;
                        }
                    }
                }
            }
            chunkNewlyFractured[chunkIndex] = localNewCount;
            chunkActiveDamaged[chunkIndex] = localActiveCount;
            chunkMaximumDamage[chunkIndex] = localMaximumDamage;
        });

    summary.activeDamagedEdgeCount = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
        summary.newlyFracturedEdgeCount += chunkNewlyFractured[chunkIndex];
        summary.activeDamagedEdgeCount += chunkActiveDamaged[chunkIndex];
        summary.maximumEdgeDamage = std::max(summary.maximumEdgeDamage, chunkMaximumDamage[chunkIndex]);
    }
}

} // namespace derivean::simulation::columnTectonics::detail
