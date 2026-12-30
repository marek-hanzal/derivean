#pragma once

#include "gpu-surfels/schema/GpuSurfelBrickMetadata.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/SparseSdfBrickPoolState.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::gpuSurfels {

// Walks the resident 4-ring Band A Sparse SDF brick pool into a dense active brick list for GPU culling, and
// optionally builds a complete set of scatter jobs when recovering from cold start or cancelled submission.
inline void collectActiveSurfelBricks(const sparseSdf::SparseSdfBrickPoolState& brickPoolState,
                                      std::vector<GpuSurfelBrickMetadata>& activeBricksOut,
                                      std::vector<sparseSdf::SparseSdfBrickBakeJob>* fullScatterJobsOut) {
    activeBricksOut.clear();
    if (fullScatterJobsOut != nullptr) {
        fullScatterJobsOut->clear();
    }
    if (!brickPoolState.initialized || brickPoolState.activeAllocatedSlotCount == 0U) {
        return;
    }
    activeBricksOut.reserve(brickPoolState.activeAllocatedSlotCount);
    if (fullScatterJobsOut != nullptr) {
        fullScatterJobsOut->reserve(brickPoolState.activeAllocatedSlotCount);
    }

    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdf::sparseSdfRingCount; ++ringIndex) {
        const auto& ring = brickPoolState.rings[ringIndex];
        const float brickEdgeMeters = ring.brickEdgeMeters;
        const std::uint32_t zSliceOffset = ringIndex * sparseSdf::sparseSdfIndirectionZSliceStride;
        const std::size_t cellCount = ring.slotByWrappedIndex.size();
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (ring.populatedByWrappedIndex[cellIndex] == 0U) {
                continue;
            }
            const std::uint32_t slotIndex = ring.slotByWrappedIndex[cellIndex];
            if (slotIndex >= sparseSdf::sparseSdfTotalBrickSlotCapacity) {
                continue;
            }
            const glm::ivec3& brickCoordinate = ring.coordinateByWrappedIndex[cellIndex];
            activeBricksOut.push_back(GpuSurfelBrickMetadata{
                .brickOriginChartAndEdgeMeters = {static_cast<float>(brickCoordinate.x) * brickEdgeMeters,
                                                  static_cast<float>(brickCoordinate.y) * brickEdgeMeters,
                                                  static_cast<float>(brickCoordinate.z) * brickEdgeMeters,
                                                  brickEdgeMeters},
                .slotAndRingMetadata = {slotIndex, ringIndex, 0U, 1U},
            });
            if (fullScatterJobsOut != nullptr) {
                fullScatterJobsOut->push_back(sparseSdf::SparseSdfBrickBakeJob{
                    .brickOriginAndRing = {brickCoordinate.x, brickCoordinate.y, brickCoordinate.z,
                                           static_cast<std::int32_t>(ringIndex)},
                    .atlasSlotAndFlags = {slotIndex, ring.horizontalDimension, ring.verticalDimension, zSliceOffset},
                });
            }
        }
    }
}

} // namespace derivean::render::gpuSurfels
