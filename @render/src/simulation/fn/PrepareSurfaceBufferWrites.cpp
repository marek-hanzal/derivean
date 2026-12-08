#include "simulation/fn/PrepareSurfaceBufferWrites.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "simulation/type/SurfaceDomainLedgerEntry.hpp"

#include <array>
#include <cstdio>

namespace derivean::render::simulation {

bool prepareSurfaceBufferWrites(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    InPlaceSurfaceBufferWrites writes
) noexcept {
    if (commandBuffer != nullptr && resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
        return false;
    }
    struct PendingCopy {
        std::uint32_t* activeIndex{};
        std::uint32_t destinationIndex{};
        SDL_GPUBuffer* source{};
        SDL_GPUBuffer* destination{};
        std::uint32_t byteCount{};
    };
    std::array<PendingCopy, 3> copies{};
    std::size_t copyCount = 0;
    const auto queueCopy = [&](const auto& slots, std::uint32_t& activeIndex, std::uint32_t destinationIndex,
                               std::uint32_t byteCount) {
        copies[copyCount++] = {&activeIndex, destinationIndex, slots[activeIndex], slots[destinationIndex], byteCount};
    };
    if (writes.surfaceCells && resources.activeSurfaceBufferIndex == resources.protectedPreRecordSurfaceBufferIndex) {
        constexpr auto surfaceByteCount = static_cast<std::uint32_t>(
            engine::gpu::gpuSurfaceTotalCellCount * sizeof(engine::gpu::GpuSurfaceCellState)
        );
        queueCopy(resources.surfaceCellStateBuffers, resources.activeSurfaceBufferIndex,
                  selectWritableSurfaceBufferIndex(resources), surfaceByteCount);
    }
    if (writes.boundaryLedger &&
        resources.activeDomainBoundaryLedgerBufferIndex == resources.protectedPreRecordDomainBoundaryLedgerBufferIndex) {
        constexpr auto ledgerByteCount = static_cast<std::uint32_t>(
            engine::gpu::gpuSurfaceDomainCount * sizeof(SurfaceDomainLedgerEntry)
        );
        queueCopy(resources.domainBoundaryLedgerBuffers, resources.activeDomainBoundaryLedgerBufferIndex,
                  selectWritableDomainBoundaryLedgerBufferIndex(resources), ledgerByteCount);
    }
    if (writes.anchorInterior &&
        resources.activeSurfaceAnchorInteriorBufferIndex == resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex) {
        queueCopy(resources.surfaceAnchorInteriorBuffers, resources.activeSurfaceAnchorInteriorBufferIndex,
                  selectWritableSurfaceAnchorInteriorBufferIndex(resources), sizeof(SurfaceAnchorInteriorColumn));
    }
    if (copyCount == 0) {
        return true;
    }
    if (commandBuffer == nullptr) {
        return false;
    }
    for (std::size_t copyIndex = 0; copyIndex < copyCount; ++copyIndex) {
        const auto& copy = copies[copyIndex];
        if (copy.source == nullptr || copy.destination == nullptr) {
            std::fprintf(stderr, "[render] Surface write preparation is missing a GPU buffer slot.\n");
            resources.failedSurfaceWriteCommandBuffer = commandBuffer;
            return false;
        }
    }

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        std::fprintf(stderr, "[render] Could not record a protected surface copy: %s\n", SDL_GetError());
        resources.failedSurfaceWriteCommandBuffer = commandBuffer;
        return false;
    }
    for (std::size_t copyIndex = 0; copyIndex < copyCount; ++copyIndex) {
        const auto& copy = copies[copyIndex];
        const SDL_GPUBufferLocation source{copy.source, 0U};
        const SDL_GPUBufferLocation destination{copy.destination, 0U};
        SDL_CopyGPUBufferToBuffer(copyPass, &source, &destination, copy.byteCount, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    for (std::size_t copyIndex = 0; copyIndex < copyCount; ++copyIndex) {
        const auto& copy = copies[copyIndex];
        *copy.activeIndex = copy.destinationIndex;
    }
    return true;
}

} // namespace derivean::render::simulation
