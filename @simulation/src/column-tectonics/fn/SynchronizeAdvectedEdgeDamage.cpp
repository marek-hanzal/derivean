#include "column-tectonics/fn/SynchronizeAdvectedEdgeDamage.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void synchronizeAdvectedEdgeDamage(planetColumns::PlanetColumns& columns,
                                   const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                   double subcycleEndSeconds, std::size_t edgeChunkSize, std::size_t edgeChunkCount,
                                   ColumnTectonicsStepScratch& scratch, ColumnTectonicsStepSummary& summary,
                                   core::WorkQueue* workQueue) {
    const std::size_t edgeCount = columns.edgeCount();
    const auto* edgeEndpointsPointer = compactGeometry.edgeEndpoints.data();
    auto& chunkNewlyFractured = scratch.chunkNewlyFractured;
    auto& chunkActiveDamaged = scratch.chunkActiveDamaged;
    auto& chunkMaximumDamage = scratch.chunkMaximumDamage;

    // Synchronize edgeDamage purely from advected cell-centered brittleDamage (geometric pair mean avoids
    // sideways halo broadening while erasing abandoned Eulerian scars as plates drift away).
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            std::uint32_t localNewCount = 0U;
            std::uint32_t localActiveCount = 0U;
            double localMaximumDamage = 0.0;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto endpoints = edgeEndpointsPointer[edgeIndex];
                const double firstDamage = columns.brittleDamage[endpoints.firstCellIndex];
                const double secondDamage = columns.brittleDamage[endpoints.secondCellIndex];
                const double product = firstDamage * secondDamage;
                const double advectedPairDamage =
                    product > 0.0 ? std::clamp(std::sqrt(product), 0.0, columnFracture::maximumDamageValue) : 0.0;
                columns.edgeDamage[edgeIndex] = advectedPairDamage;
                if (advectedPairDamage > 0.0) {
                    localMaximumDamage = std::max(localMaximumDamage, advectedPairDamage);
                    if (advectedPairDamage >= 0.10) {
                        ++localActiveCount;
                    }
                    if (columns.edgeFractureTimeSeconds[edgeIndex] < 0.0 && advectedPairDamage >= 0.50) {
                        columns.edgeFractureTimeSeconds[edgeIndex] = subcycleEndSeconds;
                        ++localNewCount;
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
