#pragma once

#include "render-graph/fn/EstimateTransientTextureBytes.hpp"
#include "render-graph/schema/RenderGraphCompilationResult.hpp"
#include "render-graph/schema/RenderGraphDefinition.hpp"

#include <cstddef>
#include <cstdint>
#include <unordered_map>

namespace derivean::render::renderGraph {

// Exhaustive deterministic verifier for a compiled FrameGraph transient aliasing schedule:
// asserts zero lifetime interval overlaps per physical slot, usage-flag containment, format/dimension/mip/size
// compatibility, and exact logical-vs-physical VRAM accounting.
[[nodiscard]] inline bool validateRenderGraphCompilation(const RenderGraphDefinition& definition,
                                                         RenderGraphCompilationResult& compilationInOut) {
    std::uint32_t overlapViolationCount = 0U;
    bool allInvariantsValid = true;

    std::unordered_map<std::uint32_t, const TransientTextureDescriptor*> texturesByIdentifier;
    texturesByIdentifier.reserve(definition.textures.size());
    for (const TransientTextureDescriptor& descriptor : definition.textures) {
        texturesByIdentifier.emplace(descriptor.resourceIdentifier, &descriptor);
    }

    std::unordered_map<std::uint32_t, const TransientBufferDescriptor*> buffersByIdentifier;
    buffersByIdentifier.reserve(definition.buffers.size());
    for (const TransientBufferDescriptor& descriptor : definition.buffers) {
        buffersByIdentifier.emplace(descriptor.resourceIdentifier, &descriptor);
    }

    for (const PhysicalTransientTextureSlot& physicalSlot : compilationInOut.physicalTextureSlots) {
        const std::size_t intervalCount = physicalSlot.occupiedLifetimes.size();
        for (std::size_t firstIndex = 0U; firstIndex < intervalCount; ++firstIndex) {
            for (std::size_t secondIndex = firstIndex + 1U; secondIndex < intervalCount; ++secondIndex) {
                if (physicalSlot.occupiedLifetimes[firstIndex].overlaps(physicalSlot.occupiedLifetimes[secondIndex])) {
                    ++overlapViolationCount;
                }
            }
        }
    }

    for (const PhysicalTransientBufferSlot& physicalSlot : compilationInOut.physicalBufferSlots) {
        const std::size_t intervalCount = physicalSlot.occupiedLifetimes.size();
        for (std::size_t firstIndex = 0U; firstIndex < intervalCount; ++firstIndex) {
            for (std::size_t secondIndex = firstIndex + 1U; secondIndex < intervalCount; ++secondIndex) {
                if (physicalSlot.occupiedLifetimes[firstIndex].overlaps(physicalSlot.occupiedLifetimes[secondIndex])) {
                    ++overlapViolationCount;
                }
            }
        }
    }

    for (const CompiledTransientTextureBinding& binding : compilationInOut.textureBindings) {
        if (!binding.lifetime.isActive()) {
            continue;
        }
        const auto descriptorIterator = texturesByIdentifier.find(binding.resourceIdentifier);
        if (descriptorIterator == texturesByIdentifier.end() ||
            binding.physicalSlotIndex >= compilationInOut.physicalTextureSlots.size()) {
            allInvariantsValid = false;
            continue;
        }
        const TransientTextureDescriptor& descriptor = *descriptorIterator->second;
        const PhysicalTransientTextureSlot& physicalSlot =
            compilationInOut.physicalTextureSlots[binding.physicalSlotIndex];
        const bool compatibleFormatAndExtent = physicalSlot.format == descriptor.format &&
                                               physicalSlot.widthPixels == descriptor.widthPixels &&
                                               physicalSlot.heightPixels == descriptor.heightPixels &&
                                               physicalSlot.sampleCount == descriptor.sampleCount &&
                                               physicalSlot.mipLevelCount >= descriptor.mipLevelCount;
        const bool usageContained = (descriptor.usageFlags & ~physicalSlot.combinedUsageFlags) == 0U;
        if (!compatibleFormatAndExtent || !usageContained) {
            allInvariantsValid = false;
        }
    }

    for (const CompiledTransientBufferBinding& binding : compilationInOut.bufferBindings) {
        if (!binding.lifetime.isActive()) {
            continue;
        }
        const auto descriptorIterator = buffersByIdentifier.find(binding.resourceIdentifier);
        if (descriptorIterator == buffersByIdentifier.end() ||
            binding.physicalSlotIndex >= compilationInOut.physicalBufferSlots.size()) {
            allInvariantsValid = false;
            continue;
        }
        const TransientBufferDescriptor& descriptor = *descriptorIterator->second;
        const PhysicalTransientBufferSlot& physicalSlot =
            compilationInOut.physicalBufferSlots[binding.physicalSlotIndex];
        const std::uint32_t alignedSizeBytes = alignTransientBufferSizeBytes(descriptor.sizeBytes);
        const bool sizeContained = physicalSlot.sizeBytes >= alignedSizeBytes;
        const bool usageContained = (descriptor.usageFlags & ~physicalSlot.combinedUsageFlags) == 0U;
        if (!sizeContained || !usageContained) {
            allInvariantsValid = false;
        }
    }

    if (compilationInOut.aliasedPhysicalBytes > compilationInOut.logicalTransientBytes ||
        compilationInOut.savedTransientBytes !=
            (compilationInOut.logicalTransientBytes - compilationInOut.aliasedPhysicalBytes)) {
        allInvariantsValid = false;
    }

    compilationInOut.overlapViolationCount = overlapViolationCount;
    compilationInOut.valid = allInvariantsValid && (overlapViolationCount == 0U);
    return compilationInOut.valid;
}

} // namespace derivean::render::renderGraph
