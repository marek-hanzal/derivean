#pragma once

#include "render-graph/fn/EstimateTransientTextureBytes.hpp"
#include "render-graph/fn/ValidateRenderGraphAsyncSchedule.hpp"
#include "render-graph/schema/RenderGraphCompilationResult.hpp"
#include "render-graph/schema/RenderGraphDefinition.hpp"

#include <cstddef>
#include <cstdint>
#include <flat_map>

namespace derivean::render::renderGraph {

// Exhaustive deterministic verifier for a compiled FrameGraph async-compute overlap schedule and transient aliasing
// layout: asserts zero RAW/WAR/WAW schedule hazards, zero execution-wave or pass-interval lifetime overlaps per
// physical slot, usage-flag containment, format/dimension/mip/size compatibility, and exact VRAM accounting.
[[nodiscard]] inline bool validateRenderGraphCompilation(const RenderGraphDefinition& definition,
                                                         RenderGraphCompilationResult& compilationInOut) {
    std::uint32_t overlapViolationCount = 0U;
    std::uint32_t waveAliasingViolationCount = 0U;
    bool allInvariantsValid = validateRenderGraphAsyncSchedule(definition, compilationInOut.asyncSchedule);

    std::flat_map<std::uint32_t, const TransientTextureDescriptor*> texturesByIdentifier;
    for (const TransientTextureDescriptor& descriptor : definition.textures) {
        texturesByIdentifier.emplace(descriptor.resourceIdentifier, &descriptor);
    }

    std::flat_map<std::uint32_t, const TransientBufferDescriptor*> buffersByIdentifier;
    for (const TransientBufferDescriptor& descriptor : definition.buffers) {
        buffersByIdentifier.emplace(descriptor.resourceIdentifier, &descriptor);
    }

    const auto checkSlotLifetimePairs = [&](const std::vector<TransientResourceLifetime>& occupiedLifetimes) noexcept {
        const std::size_t intervalCount = occupiedLifetimes.size();
        for (std::size_t firstIndex = 0U; firstIndex < intervalCount; ++firstIndex) {
            for (std::size_t secondIndex = firstIndex + 1U; secondIndex < intervalCount; ++secondIndex) {
                const TransientResourceLifetime& firstLifetime = occupiedLifetimes[firstIndex];
                const TransientResourceLifetime& secondLifetime = occupiedLifetimes[secondIndex];
                const bool waveOverlaps = firstLifetime.overlapsWave(secondLifetime);
                const bool passOverlaps = firstLifetime.overlaps(secondLifetime);
                if (waveOverlaps) {
                    ++waveAliasingViolationCount;
                }
                if (waveOverlaps || (!definition.enableAsyncComputeOverlap && passOverlaps)) {
                    ++overlapViolationCount;
                }
            }
        }
    };

    for (const PhysicalTransientTextureSlot& physicalSlot : compilationInOut.physicalTextureSlots) {
        checkSlotLifetimePairs(physicalSlot.occupiedLifetimes);
    }

    for (const PhysicalTransientBufferSlot& physicalSlot : compilationInOut.physicalBufferSlots) {
        checkSlotLifetimePairs(physicalSlot.occupiedLifetimes);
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
    compilationInOut.waveAliasingViolationCount = waveAliasingViolationCount;
    compilationInOut.valid = allInvariantsValid && (overlapViolationCount == 0U) && (waveAliasingViolationCount == 0U);
    return compilationInOut.valid;
}

} // namespace derivean::render::renderGraph
