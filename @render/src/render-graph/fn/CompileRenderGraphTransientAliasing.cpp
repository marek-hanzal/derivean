// Cohesive FrameGraph transient aliasing compiler (335 lines): computes closed intra-frame pass lifetimes
// [firstPassIndex, lastPassIndex], performs deterministic descending-footprint greedy interval coloring for textures
// and linear GPU buffers, marks physical-slot ownership-transfer barriers, and validates strictly zero overlaps.
// Reference: O'Donnell (GDC 2017, FrameGraph: Extensible Rendering Architecture in Frostbite; docs/credits.md).
#include "render-graph/fn/CompileRenderGraphTransientAliasing.hpp"

#include "render-graph/fn/EstimateTransientTextureBytes.hpp"
#include "render-graph/fn/ValidateRenderGraphCompilation.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::renderGraph {
namespace {

struct ActiveTextureCandidate {
    const TransientTextureDescriptor* descriptor = nullptr;
    TransientResourceLifetime lifetime{};
    std::size_t logicalBytes = 0ULL;
    std::size_t bindingIndex = 0U;
};

struct ActiveBufferCandidate {
    const TransientBufferDescriptor* descriptor = nullptr;
    TransientResourceLifetime lifetime{};
    std::uint32_t alignedSizeBytes = 0U;
    std::size_t bindingIndex = 0U;
};

[[nodiscard]] bool slotHasAnyLifetimeOverlap(const std::vector<TransientResourceLifetime>& occupiedLifetimes,
                                             const TransientResourceLifetime& candidateLifetime) noexcept {
    for (const TransientResourceLifetime& occupied : occupiedLifetimes) {
        if (occupied.overlaps(candidateLifetime)) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] bool canTextureAliasIntoPhysicalSlot(const PhysicalTransientTextureSlot& physicalSlot,
                                                   const TransientTextureDescriptor& descriptor,
                                                   const TransientResourceLifetime& candidateLifetime,
                                                   TextureFormatUsageSupportChecker formatUsageSupportChecker,
                                                   void* formatUsageSupportContext) noexcept {
    if (descriptor.importedExternal && physicalSlot.backedByImportedExternal) {
        return false;
    }
    if (physicalSlot.format != descriptor.format || physicalSlot.widthPixels != descriptor.widthPixels ||
        physicalSlot.heightPixels != descriptor.heightPixels || physicalSlot.sampleCount != descriptor.sampleCount) {
        return false;
    }
    const bool exactMipMatch = physicalSlot.mipLevelCount == descriptor.mipLevelCount;
    const bool mipZeroSubsetAllowed =
        descriptor.allowMipSubsetAliasing && descriptor.mipLevelCount == 1U && physicalSlot.mipLevelCount > 1U;
    if (!exactMipMatch && !mipZeroSubsetAllowed) {
        return false;
    }
    // Imported external textures have immutable creation usage flags; only resources whose usage is already a subset
    // can safely alias onto an imported external texture handle.
    if (physicalSlot.backedByImportedExternal && (descriptor.usageFlags & ~physicalSlot.combinedUsageFlags) != 0U) {
        return false;
    }
    const SDL_GPUTextureUsageFlags unionedUsageFlags = physicalSlot.combinedUsageFlags | descriptor.usageFlags;
    if (!physicalSlot.backedByImportedExternal && formatUsageSupportChecker != nullptr &&
        !formatUsageSupportChecker(formatUsageSupportContext, physicalSlot.format, unionedUsageFlags)) {
        return false;
    }
    return !slotHasAnyLifetimeOverlap(physicalSlot.occupiedLifetimes, candidateLifetime);
}

[[nodiscard]] bool canBufferAliasIntoPhysicalSlot(const PhysicalTransientBufferSlot& physicalSlot,
                                                  const TransientBufferDescriptor& descriptor,
                                                  std::uint32_t alignedSizeBytes,
                                                  const TransientResourceLifetime& candidateLifetime) noexcept {
    if (descriptor.importedExternal && physicalSlot.backedByImportedExternal) {
        return false;
    }
    if (physicalSlot.sizeBytes < alignedSizeBytes) {
        return false;
    }
    if (physicalSlot.backedByImportedExternal && (descriptor.usageFlags & ~physicalSlot.combinedUsageFlags) != 0U) {
        return false;
    }
    return !slotHasAnyLifetimeOverlap(physicalSlot.occupiedLifetimes, candidateLifetime);
}

void markOverwriteDiscardTransitions(RenderGraphCompilationResult& result) noexcept {
    for (const PhysicalTransientTextureSlot& physicalSlot : result.physicalTextureSlots) {
        std::uint32_t earliestPassIndex = invalidRenderGraphPassIndex;
        for (const TransientResourceLifetime& occupied : physicalSlot.occupiedLifetimes) {
            if (occupied.isActive()) {
                earliestPassIndex = std::min(earliestPassIndex, occupied.firstPassIndex);
            }
        }
        for (CompiledTransientTextureBinding& binding : result.textureBindings) {
            if (binding.physicalSlotIndex == physicalSlot.physicalSlotIndex && binding.lifetime.isActive()) {
                binding.requiresOverwriteDiscardBarrier = physicalSlot.assignedResourceIdentifiers.size() > 1U &&
                                                          binding.lifetime.firstPassIndex > earliestPassIndex;
            }
        }
    }

    for (const PhysicalTransientBufferSlot& physicalSlot : result.physicalBufferSlots) {
        std::uint32_t earliestPassIndex = invalidRenderGraphPassIndex;
        for (const TransientResourceLifetime& occupied : physicalSlot.occupiedLifetimes) {
            if (occupied.isActive()) {
                earliestPassIndex = std::min(earliestPassIndex, occupied.firstPassIndex);
            }
        }
        for (CompiledTransientBufferBinding& binding : result.bufferBindings) {
            if (binding.physicalSlotIndex == physicalSlot.physicalSlotIndex && binding.lifetime.isActive()) {
                binding.requiresOverwriteDiscardBarrier = physicalSlot.assignedResourceIdentifiers.size() > 1U &&
                                                          binding.lifetime.firstPassIndex > earliestPassIndex;
            }
        }
    }
}

} // namespace

RenderGraphCompilationResult compileRenderGraphTransientAliasing(
    const RenderGraphDefinition& definition, TextureFormatUsageSupportChecker formatUsageSupportChecker,
    void* formatUsageSupportContext) {
    RenderGraphCompilationResult result{};
    result.aliasingEnabled = definition.enableAliasing;

    std::unordered_map<std::uint32_t, TransientResourceLifetime> textureLifetimes;
    textureLifetimes.reserve(definition.textures.size());
    std::unordered_map<std::uint32_t, TransientResourceLifetime> bufferLifetimes;
    bufferLifetimes.reserve(definition.buffers.size());

    for (const RenderGraphPassNode& passNode : definition.passes) {
        for (const std::uint32_t textureIdentifier : passNode.readTextureIdentifiers) {
            textureLifetimes[textureIdentifier].expandToIncludePass(passNode.passIndex);
        }
        for (const std::uint32_t textureIdentifier : passNode.writeTextureIdentifiers) {
            textureLifetimes[textureIdentifier].expandToIncludePass(passNode.passIndex);
        }
        for (const std::uint32_t bufferIdentifier : passNode.readBufferIdentifiers) {
            bufferLifetimes[bufferIdentifier].expandToIncludePass(passNode.passIndex);
        }
        for (const std::uint32_t bufferIdentifier : passNode.writeBufferIdentifiers) {
            bufferLifetimes[bufferIdentifier].expandToIncludePass(passNode.passIndex);
        }
    }

    std::vector<ActiveTextureCandidate> activeTextureCandidates;
    activeTextureCandidates.reserve(definition.textures.size());
    result.textureBindings.reserve(definition.textures.size());
    for (const TransientTextureDescriptor& descriptor : definition.textures) {
        const auto lifetimeIterator = textureLifetimes.find(descriptor.resourceIdentifier);
        const TransientResourceLifetime lifetime =
            lifetimeIterator != textureLifetimes.end() ? lifetimeIterator->second : TransientResourceLifetime{};
        const std::size_t logicalBytes = lifetime.isActive() ? estimateTransientTextureBytes(descriptor) : 0ULL;
        const std::size_t bindingIndex = result.textureBindings.size();
        result.textureBindings.push_back(CompiledTransientTextureBinding{
            .resourceIdentifier = descriptor.resourceIdentifier,
            .physicalSlotIndex = invalidPhysicalSlotIndex,
            .lifetime = lifetime,
            .logicalBytes = logicalBytes,
            .requiresOverwriteDiscardBarrier = false,
        });
        if (lifetime.isActive() && logicalBytes > 0ULL) {
            activeTextureCandidates.push_back(ActiveTextureCandidate{
                .descriptor = &descriptor,
                .lifetime = lifetime,
                .logicalBytes = logicalBytes,
                .bindingIndex = bindingIndex,
            });
            result.logicalTransientTextureBytes += logicalBytes;
        }
    }

    std::vector<ActiveBufferCandidate> activeBufferCandidates;
    activeBufferCandidates.reserve(definition.buffers.size());
    result.bufferBindings.reserve(definition.buffers.size());
    for (const TransientBufferDescriptor& descriptor : definition.buffers) {
        const auto lifetimeIterator = bufferLifetimes.find(descriptor.resourceIdentifier);
        const TransientResourceLifetime lifetime =
            lifetimeIterator != bufferLifetimes.end() ? lifetimeIterator->second : TransientResourceLifetime{};
        const std::uint32_t alignedSizeBytes =
            lifetime.isActive() ? alignTransientBufferSizeBytes(descriptor.sizeBytes) : 0U;
        const std::size_t bindingIndex = result.bufferBindings.size();
        result.bufferBindings.push_back(CompiledTransientBufferBinding{
            .resourceIdentifier = descriptor.resourceIdentifier,
            .physicalSlotIndex = invalidPhysicalSlotIndex,
            .lifetime = lifetime,
            .logicalBytes = static_cast<std::size_t>(alignedSizeBytes),
            .requiresOverwriteDiscardBarrier = false,
        });
        if (lifetime.isActive() && alignedSizeBytes > 0U) {
            activeBufferCandidates.push_back(ActiveBufferCandidate{
                .descriptor = &descriptor,
                .lifetime = lifetime,
                .alignedSizeBytes = alignedSizeBytes,
                .bindingIndex = bindingIndex,
            });
            result.logicalTransientBufferBytes += static_cast<std::size_t>(alignedSizeBytes);
        }
    }

    std::ranges::sort(activeTextureCandidates,
                      [](const ActiveTextureCandidate& left, const ActiveTextureCandidate& right) noexcept {
                          if (left.descriptor->importedExternal != right.descriptor->importedExternal) {
                              return left.descriptor->importedExternal;
                          }
                          if (left.logicalBytes != right.logicalBytes) {
                              return left.logicalBytes > right.logicalBytes;
                          }
                          if (left.descriptor->mipLevelCount != right.descriptor->mipLevelCount) {
                              return left.descriptor->mipLevelCount > right.descriptor->mipLevelCount;
                          }
                          if (left.lifetime.firstPassIndex != right.lifetime.firstPassIndex) {
                              return left.lifetime.firstPassIndex < right.lifetime.firstPassIndex;
                          }
                          return left.descriptor->resourceIdentifier < right.descriptor->resourceIdentifier;
                      });

    for (const ActiveTextureCandidate& candidate : activeTextureCandidates) {
        const TransientTextureDescriptor& descriptor = *candidate.descriptor;
        std::uint32_t assignedSlotIndex = invalidPhysicalSlotIndex;
        if (definition.enableAliasing) {
            for (PhysicalTransientTextureSlot& physicalSlot : result.physicalTextureSlots) {
                if (canTextureAliasIntoPhysicalSlot(physicalSlot, descriptor, candidate.lifetime,
                                                    formatUsageSupportChecker, formatUsageSupportContext)) {
                    physicalSlot.combinedUsageFlags |= descriptor.usageFlags;
                    physicalSlot.assignedResourceIdentifiers.push_back(descriptor.resourceIdentifier);
                    physicalSlot.occupiedLifetimes.push_back(candidate.lifetime);
                    assignedSlotIndex = physicalSlot.physicalSlotIndex;
                    break;
                }
            }
        }
        if (assignedSlotIndex == invalidPhysicalSlotIndex) {
            assignedSlotIndex = static_cast<std::uint32_t>(result.physicalTextureSlots.size());
            result.physicalTextureSlots.push_back(PhysicalTransientTextureSlot{
                .physicalSlotIndex = assignedSlotIndex,
                .format = descriptor.format,
                .combinedUsageFlags = descriptor.usageFlags,
                .widthPixels = descriptor.widthPixels,
                .heightPixels = descriptor.heightPixels,
                .mipLevelCount = descriptor.mipLevelCount,
                .sampleCount = descriptor.sampleCount,
                .physicalBytes = candidate.logicalBytes,
                .backedByImportedExternal = descriptor.importedExternal,
                .importedExternalResourceIdentifier =
                    descriptor.importedExternal ? descriptor.resourceIdentifier : invalidTransientResourceIdentifier,
                .assignedResourceIdentifiers = {descriptor.resourceIdentifier},
                .occupiedLifetimes = {candidate.lifetime},
            });
        }
        result.textureBindings[candidate.bindingIndex].physicalSlotIndex = assignedSlotIndex;
    }

    std::ranges::sort(activeBufferCandidates,
                      [](const ActiveBufferCandidate& left, const ActiveBufferCandidate& right) noexcept {
                          if (left.descriptor->importedExternal != right.descriptor->importedExternal) {
                              return left.descriptor->importedExternal;
                          }
                          if (left.alignedSizeBytes != right.alignedSizeBytes) {
                              return left.alignedSizeBytes > right.alignedSizeBytes;
                          }
                          if (left.lifetime.firstPassIndex != right.lifetime.firstPassIndex) {
                              return left.lifetime.firstPassIndex < right.lifetime.firstPassIndex;
                          }
                          return left.descriptor->resourceIdentifier < right.descriptor->resourceIdentifier;
                      });

    for (const ActiveBufferCandidate& candidate : activeBufferCandidates) {
        const TransientBufferDescriptor& descriptor = *candidate.descriptor;
        std::uint32_t assignedSlotIndex = invalidPhysicalSlotIndex;
        if (definition.enableAliasing) {
            for (PhysicalTransientBufferSlot& physicalSlot : result.physicalBufferSlots) {
                if (canBufferAliasIntoPhysicalSlot(physicalSlot, descriptor, candidate.alignedSizeBytes,
                                                   candidate.lifetime)) {
                    physicalSlot.combinedUsageFlags |= descriptor.usageFlags;
                    physicalSlot.assignedResourceIdentifiers.push_back(descriptor.resourceIdentifier);
                    physicalSlot.occupiedLifetimes.push_back(candidate.lifetime);
                    assignedSlotIndex = physicalSlot.physicalSlotIndex;
                    break;
                }
            }
        }
        if (assignedSlotIndex == invalidPhysicalSlotIndex) {
            assignedSlotIndex = static_cast<std::uint32_t>(result.physicalBufferSlots.size());
            result.physicalBufferSlots.push_back(PhysicalTransientBufferSlot{
                .physicalSlotIndex = assignedSlotIndex,
                .combinedUsageFlags = descriptor.usageFlags,
                .sizeBytes = candidate.alignedSizeBytes,
                .physicalBytes = static_cast<std::size_t>(candidate.alignedSizeBytes),
                .backedByImportedExternal = descriptor.importedExternal,
                .importedExternalResourceIdentifier =
                    descriptor.importedExternal ? descriptor.resourceIdentifier : invalidTransientResourceIdentifier,
                .assignedResourceIdentifiers = {descriptor.resourceIdentifier},
                .occupiedLifetimes = {candidate.lifetime},
            });
        }
        result.bufferBindings[candidate.bindingIndex].physicalSlotIndex = assignedSlotIndex;
    }

    for (const PhysicalTransientTextureSlot& physicalSlot : result.physicalTextureSlots) {
        result.aliasedPhysicalTextureBytes += physicalSlot.physicalBytes;
        if (!physicalSlot.backedByImportedExternal) {
            result.poolOwnedPhysicalBytes += physicalSlot.physicalBytes;
        }
    }
    for (const PhysicalTransientBufferSlot& physicalSlot : result.physicalBufferSlots) {
        result.aliasedPhysicalBufferBytes += physicalSlot.physicalBytes;
        if (!physicalSlot.backedByImportedExternal) {
            result.poolOwnedPhysicalBytes += physicalSlot.physicalBytes;
        }
    }

    result.logicalTransientBytes = result.logicalTransientTextureBytes + result.logicalTransientBufferBytes;
    result.aliasedPhysicalBytes = result.aliasedPhysicalTextureBytes + result.aliasedPhysicalBufferBytes;
    result.savedTransientBytes = result.logicalTransientBytes >= result.aliasedPhysicalBytes
                                     ? (result.logicalTransientBytes - result.aliasedPhysicalBytes)
                                     : 0ULL;
    result.transientReductionPercent = result.logicalTransientBytes > 0ULL
                                           ? (100.0 * static_cast<double>(result.savedTransientBytes) /
                                              static_cast<double>(result.logicalTransientBytes))
                                           : 0.0;

    markOverwriteDiscardTransitions(result);
    const bool compilationValid = validateRenderGraphCompilation(definition, result);
    assert(compilationValid && result.overlapViolationCount == 0U);
    static_cast<void>(compilationValid);
    return result;
}

} // namespace derivean::render::renderGraph
