#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"
#include "render-graph/schema/RenderGraphAsyncSchedule.hpp"
#include "render-graph/schema/TransientResourceLifetime.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::renderGraph {

// Compiled physical SDL_GPUTexture slot shared by one or more non-overlapping logical transient textures.
struct PhysicalTransientTextureSlot {
    std::uint32_t physicalSlotIndex = 0U;
    SDL_GPUTextureFormat format = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTextureUsageFlags combinedUsageFlags = 0U;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::uint32_t mipLevelCount = 1U;
    SDL_GPUSampleCount sampleCount = SDL_GPU_SAMPLECOUNT_1;
    std::size_t physicalBytes = 0U;
    bool backedByImportedExternal = false;
    std::uint32_t importedExternalResourceIdentifier = invalidTransientResourceIdentifier;
    std::vector<std::uint32_t> assignedResourceIdentifiers{};
    std::vector<TransientResourceLifetime> occupiedLifetimes{};
};

// Compiled physical SDL_GPUBuffer slot shared by one or more non-overlapping logical transient buffers.
struct PhysicalTransientBufferSlot {
    std::uint32_t physicalSlotIndex = 0U;
    SDL_GPUBufferUsageFlags combinedUsageFlags = 0U;
    std::uint32_t sizeBytes = 0U;
    std::size_t physicalBytes = 0U;
    bool backedByImportedExternal = false;
    std::uint32_t importedExternalResourceIdentifier = invalidTransientResourceIdentifier;
    std::vector<std::uint32_t> assignedResourceIdentifiers{};
    std::vector<TransientResourceLifetime> occupiedLifetimes{};
};

// Resolved physical slot assignment and lifetime metadata for one logical transient texture.
struct CompiledTransientTextureBinding {
    std::uint32_t resourceIdentifier = invalidTransientResourceIdentifier;
    std::uint32_t physicalSlotIndex = invalidPhysicalSlotIndex;
    TransientResourceLifetime lifetime{};
    std::size_t logicalBytes = 0U;
    bool requiresOverwriteDiscardBarrier = false;
};

// Resolved physical slot assignment and lifetime metadata for one logical transient buffer.
struct CompiledTransientBufferBinding {
    std::uint32_t resourceIdentifier = invalidTransientResourceIdentifier;
    std::uint32_t physicalSlotIndex = invalidPhysicalSlotIndex;
    TransientResourceLifetime lifetime{};
    std::size_t logicalBytes = 0U;
    bool requiresOverwriteDiscardBarrier = false;
};

// Deterministic output of the FrameGraph transient lifetime aliasing compiler (O'Donnell GDC 2017; docs/credits.md).
struct RenderGraphCompilationResult {
    bool valid = false;
    bool aliasingEnabled = true;
    std::vector<PhysicalTransientTextureSlot> physicalTextureSlots{};
    std::vector<PhysicalTransientBufferSlot> physicalBufferSlots{};
    std::vector<CompiledTransientTextureBinding> textureBindings{};
    std::vector<CompiledTransientBufferBinding> bufferBindings{};
    std::size_t logicalTransientTextureBytes = 0U;
    std::size_t aliasedPhysicalTextureBytes = 0U;
    std::size_t logicalTransientBufferBytes = 0U;
    std::size_t aliasedPhysicalBufferBytes = 0U;
    std::size_t logicalTransientBytes = 0U;
    std::size_t aliasedPhysicalBytes = 0U;
    std::size_t poolOwnedPhysicalBytes = 0U;
    std::size_t savedTransientBytes = 0U;
    double transientReductionPercent = 0.0;
    std::uint32_t overlapViolationCount = 0U;
    std::uint32_t waveAliasingViolationCount = 0U;
    RenderGraphAsyncSchedule asyncSchedule{};
};

} // namespace derivean::render::renderGraph
