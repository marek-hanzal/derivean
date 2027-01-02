#pragma once

#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

// Module-shared thread_local routing workspace reused across evolveColumnHydrosphere and
// relevelHydrostaticSurfaceBasins to avoid duplicate ~5 MB DepressionMergeTree and routing-vector residency.
struct HydrosphereRoutingWorkspace {
    std::vector<double> unloadedBedrockElevations;
    std::vector<double> routedColumnWaterMass;
    std::vector<std::uint8_t> subBoilingMask;
    DepressionMergeTree mergeTree{};

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(unloadedBedrockElevations, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(routedColumnWaterMass, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(subBoilingMask, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(mergeTree.unloadedElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(mergeTree.sortedCellIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(mergeTree.downslopeReceiverCellIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(mergeTree.leafPitCellIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(mergeTree.cellOwnerNodeIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(mergeTree.pitCellToLeafNodeIndices, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(mergeTree.childNodeIndices, minimumColumnCapacity / 4U);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(unloadedBedrockElevations);
        scratchMemory::returnPooledVector(routedColumnWaterMass);
        scratchMemory::returnPooledVector(subBoilingMask);
        scratchMemory::returnPooledVector(mergeTree.unloadedElevationMeters);
        scratchMemory::returnPooledVector(mergeTree.sortedCellIndices);
        scratchMemory::returnPooledVector(mergeTree.downslopeReceiverCellIndices);
        scratchMemory::returnPooledVector(mergeTree.leafPitCellIndices);
        scratchMemory::returnPooledVector(mergeTree.cellOwnerNodeIndices);
        scratchMemory::returnPooledVector(mergeTree.pitCellToLeafNodeIndices);
        scratchMemory::returnPooledVector(mergeTree.childNodeIndices);
    }
};

[[nodiscard]] HydrosphereRoutingWorkspace& acquireThreadLocalHydrosphereRoutingWorkspace() noexcept;

} // namespace derivean::simulation::columnHydrosphere::detail
