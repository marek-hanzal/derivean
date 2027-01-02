// Cohesive RAII transient GPU memory pool (316 lines): compiles topology-hashed FrameGraph aliasing schedules,
// allocates non-imported SDL_GPUTexture and SDL_GPUBuffer slots once per backing resolution (zero per-frame steady
// allocations), binds imported external frame handles, and reports logical-vs-aliased VRAM telemetry.
#include "render-graph/service/TransientGpuResourcePool.hpp"

#include "render-graph/fn/CompileRenderGraphTransientAliasing.hpp"

#include <algorithm>
#include <span>
#include <utility>

namespace derivean::render::renderGraph {
namespace {

[[nodiscard]] bool checkSdlTextureFormatAndUsageSupport(void* userContext, SDL_GPUTextureFormat format,
                                                        SDL_GPUTextureUsageFlags usageFlags) noexcept {
    auto* device = static_cast<SDL_GPUDevice*>(userContext);
    return device != nullptr && SDL_GPUTextureSupportsFormat(device, format, SDL_GPU_TEXTURETYPE_2D, usageFlags);
}

[[nodiscard]] SDL_GPUTexture* findExternalTextureHandle(const ExternalTransientResourceBindings& externalBindings,
                                                        std::uint32_t resourceIdentifier) noexcept {
    for (const ExternalTransientTextureBinding& binding : externalBindings.textures) {
        if (binding.resourceIdentifier == resourceIdentifier) {
            return binding.textureHandle;
        }
    }
    return nullptr;
}

[[nodiscard]] SDL_GPUBuffer* findExternalBufferHandle(const ExternalTransientResourceBindings& externalBindings,
                                                      std::uint32_t resourceIdentifier) noexcept {
    for (const ExternalTransientBufferBinding& binding : externalBindings.buffers) {
        if (binding.resourceIdentifier == resourceIdentifier) {
            return binding.bufferHandle;
        }
    }
    return nullptr;
}

template <typename BindingType>
void rebuildActiveResourceSlotMap(std::span<const BindingType> bindings,
                                  std::flat_map<std::uint32_t, std::uint32_t>& slotMapOut) {
    std::vector<std::pair<std::uint32_t, std::uint32_t>> activeMappings;
    activeMappings.reserve(bindings.size());
    for (const BindingType& binding : bindings) {
        if (binding.lifetime.isActive() && binding.physicalSlotIndex != invalidPhysicalSlotIndex) {
            activeMappings.emplace_back(binding.resourceIdentifier, binding.physicalSlotIndex);
        }
    }
    std::ranges::stable_sort(activeMappings, {}, &std::pair<std::uint32_t, std::uint32_t>::first);
    std::vector<std::uint32_t> sortedKeys;
    std::vector<std::uint32_t> sortedSlots;
    sortedKeys.reserve(activeMappings.size());
    sortedSlots.reserve(activeMappings.size());
    for (const auto& [resourceIdentifier, physicalSlotIndex] : activeMappings) {
        if (!sortedKeys.empty() && sortedKeys.back() == resourceIdentifier) {
            continue;
        }
        sortedKeys.push_back(resourceIdentifier);
        sortedSlots.push_back(physicalSlotIndex);
    }
    slotMapOut.replace(std::move(sortedKeys), std::move(sortedSlots));
}

} // namespace

TransientGpuResourcePool::~TransientGpuResourcePool() {
    release();
}

bool TransientGpuResourcePool::initialize(SDL_GPUDevice* device) noexcept {
    if (device == nullptr) {
        return false;
    }
    if (device_ == device) {
        return true;
    }
    release();
    device_ = device;
    return true;
}

void TransientGpuResourcePool::releaseOwnedPhysicalSlots() noexcept {
    if (device_ != nullptr) {
        for (std::size_t slotIndex = 0U; slotIndex < physicalTextureHandles_.size(); ++slotIndex) {
            if (slotIndex < physicalTextureOwned_.size() && physicalTextureOwned_[slotIndex] &&
                physicalTextureHandles_[slotIndex] != nullptr) {
                SDL_ReleaseGPUTexture(device_, physicalTextureHandles_[slotIndex]);
            }
        }
        for (std::size_t slotIndex = 0U; slotIndex < physicalBufferHandles_.size(); ++slotIndex) {
            if (slotIndex < physicalBufferOwned_.size() && physicalBufferOwned_[slotIndex] &&
                physicalBufferHandles_[slotIndex] != nullptr) {
                SDL_ReleaseGPUBuffer(device_, physicalBufferHandles_[slotIndex]);
            }
        }
    }
    physicalTextureHandles_.clear();
    physicalTextureOwned_.clear();
    physicalBufferHandles_.clear();
    physicalBufferOwned_.clear();
    textureIdentifierToSlot_.clear();
    bufferIdentifierToSlot_.clear();
    compilationResult_ = {};
    hasCompiledPlan_ = false;
    cachedTopologySignatureHash_ = 0ULL;
}

void TransientGpuResourcePool::release() noexcept {
    releaseOwnedPhysicalSlots();
    device_ = nullptr;
    cachedAliasingEnabled_ = true;
    cachedAsyncComputeOverlapEnabled_ = true;
    poolRecompilationCount_ = 0U;
    totalGpuAllocationEvents_ = 0U;
    telemetry_ = {};
}

bool TransientGpuResourcePool::bindExternalHandles(const ExternalTransientResourceBindings& externalBindings) noexcept {
    for (const PhysicalTransientTextureSlot& physicalSlot : compilationResult_.physicalTextureSlots) {
        if (!physicalSlot.backedByImportedExternal) {
            continue;
        }
        SDL_GPUTexture* externalTexture =
            findExternalTextureHandle(externalBindings, physicalSlot.importedExternalResourceIdentifier);
        if (externalTexture == nullptr) {
            return false;
        }
        physicalTextureHandles_[physicalSlot.physicalSlotIndex] = externalTexture;
    }
    for (const PhysicalTransientBufferSlot& physicalSlot : compilationResult_.physicalBufferSlots) {
        if (!physicalSlot.backedByImportedExternal) {
            continue;
        }
        SDL_GPUBuffer* externalBuffer =
            findExternalBufferHandle(externalBindings, physicalSlot.importedExternalResourceIdentifier);
        if (externalBuffer == nullptr) {
            return false;
        }
        physicalBufferHandles_[physicalSlot.physicalSlotIndex] = externalBuffer;
    }
    return true;
}

void TransientGpuResourcePool::refreshTelemetry(std::uint32_t frameAllocationCount) noexcept {
    std::uint32_t activeLogicalTextureCount = 0U;
    for (const CompiledTransientTextureBinding& binding : compilationResult_.textureBindings) {
        if (binding.lifetime.isActive() && binding.physicalSlotIndex != invalidPhysicalSlotIndex) {
            ++activeLogicalTextureCount;
        }
    }
    std::uint32_t activeLogicalBufferCount = 0U;
    for (const CompiledTransientBufferBinding& binding : compilationResult_.bufferBindings) {
        if (binding.lifetime.isActive() && binding.physicalSlotIndex != invalidPhysicalSlotIndex) {
            ++activeLogicalBufferCount;
        }
    }

    const RenderGraphAsyncSchedule& asyncSchedule = compilationResult_.asyncSchedule;
    telemetry_ = TransientPoolTelemetry{
        .logicalTransientBytes = compilationResult_.logicalTransientBytes,
        .aliasedPhysicalBytes = compilationResult_.aliasedPhysicalBytes,
        .poolOwnedPhysicalBytes = compilationResult_.poolOwnedPhysicalBytes,
        .savedTransientBytes = compilationResult_.savedTransientBytes,
        .transientReductionPercent = compilationResult_.transientReductionPercent,
        .logicalTextureCount = activeLogicalTextureCount,
        .logicalBufferCount = activeLogicalBufferCount,
        .aliasedTextureSlotCount = static_cast<std::uint32_t>(compilationResult_.physicalTextureSlots.size()),
        .aliasedBufferSlotCount = static_cast<std::uint32_t>(compilationResult_.physicalBufferSlots.size()),
        .poolRecompilationCount = poolRecompilationCount_,
        .totalGpuAllocationEvents = totalGpuAllocationEvents_,
        .steadyStatePerFrameAllocations = frameAllocationCount,
        .overlapViolationCount = compilationResult_.overlapViolationCount,
        .waveAliasingViolationCount = compilationResult_.waveAliasingViolationCount,
        .executionWaveCount = asyncSchedule.executionWaveCount,
        .overlappedWaveCount = asyncSchedule.overlappedWaveCount,
        .asyncComputeOverlappedPassCount = asyncSchedule.asyncComputeOverlappedPassCount,
        .crossQueueSyncPointCount = asyncSchedule.crossQueueSyncPointCount,
        .eliminatedComputeBarrierCount = asyncSchedule.eliminatedComputeBarrierCount,
        .asyncComputeCommandBufferCount = asyncSchedule.asyncComputeCommandBufferCount,
        .unresolvedHazardCount = asyncSchedule.unresolvedHazardCount,
        .aliasingEnabled = compilationResult_.aliasingEnabled,
        .asyncComputeOverlapEnabled = asyncSchedule.asyncComputeOverlapEnabled,
    };
}

bool TransientGpuResourcePool::rebindCachedTopology(std::uint64_t topologySignatureHash, bool enableAliasing,
                                                    const ExternalTransientResourceBindings& externalBindings,
                                                    bool enableAsyncComputeOverlap) noexcept {
    if (device_ == nullptr ||
        !matchesCachedTopology(topologySignatureHash, enableAliasing, enableAsyncComputeOverlap)) {
        return false;
    }
    if (!bindExternalHandles(externalBindings)) {
        return false;
    }
    refreshTelemetry(0U);
    return true;
}

bool TransientGpuResourcePool::prepareForGraph(const RenderGraphDefinition& definition,
                                               std::uint64_t topologySignatureHash,
                                               const ExternalTransientResourceBindings& externalBindings) noexcept {
    if (device_ == nullptr) {
        return false;
    }
    if (matchesCachedTopology(topologySignatureHash, definition.enableAliasing, definition.enableAsyncComputeOverlap)) {
        return rebindCachedTopology(topologySignatureHash, definition.enableAliasing, externalBindings,
                                    definition.enableAsyncComputeOverlap);
    }

    try {
        releaseOwnedPhysicalSlots();
        compilationResult_ =
            compileRenderGraphTransientAliasing(definition, &checkSdlTextureFormatAndUsageSupport, device_);
        if (!compilationResult_.valid || compilationResult_.overlapViolationCount != 0U ||
            compilationResult_.waveAliasingViolationCount != 0U) {
            compilationResult_ = {};
            return false;
        }

        physicalTextureHandles_.assign(compilationResult_.physicalTextureSlots.size(), nullptr);
        physicalTextureOwned_.assign(compilationResult_.physicalTextureSlots.size(), false);
        physicalBufferHandles_.assign(compilationResult_.physicalBufferSlots.size(), nullptr);
        physicalBufferOwned_.assign(compilationResult_.physicalBufferSlots.size(), false);

        std::uint32_t allocatedHandleCount = 0U;
        for (const PhysicalTransientTextureSlot& physicalSlot : compilationResult_.physicalTextureSlots) {
            if (physicalSlot.backedByImportedExternal) {
                continue;
            }
            const SDL_GPUTextureCreateInfo textureCreateInformation{
                .type = SDL_GPU_TEXTURETYPE_2D,
                .format = physicalSlot.format,
                .usage = physicalSlot.combinedUsageFlags,
                .width = physicalSlot.widthPixels,
                .height = physicalSlot.heightPixels,
                .layer_count_or_depth = 1U,
                .num_levels = physicalSlot.mipLevelCount,
                .sample_count = physicalSlot.sampleCount,
                .props = 0U,
            };
            SDL_GPUTexture* createdTexture = SDL_CreateGPUTexture(device_, &textureCreateInformation);
            if (createdTexture == nullptr) {
                releaseOwnedPhysicalSlots();
                return false;
            }
            physicalTextureHandles_[physicalSlot.physicalSlotIndex] = createdTexture;
            physicalTextureOwned_[physicalSlot.physicalSlotIndex] = true;
            ++allocatedHandleCount;
        }

        for (const PhysicalTransientBufferSlot& physicalSlot : compilationResult_.physicalBufferSlots) {
            if (physicalSlot.backedByImportedExternal) {
                continue;
            }
            const SDL_GPUBufferCreateInfo bufferCreateInformation{
                .usage = physicalSlot.combinedUsageFlags,
                .size = physicalSlot.sizeBytes,
                .props = 0U,
            };
            SDL_GPUBuffer* createdBuffer = SDL_CreateGPUBuffer(device_, &bufferCreateInformation);
            if (createdBuffer == nullptr) {
                releaseOwnedPhysicalSlots();
                return false;
            }
            physicalBufferHandles_[physicalSlot.physicalSlotIndex] = createdBuffer;
            physicalBufferOwned_[physicalSlot.physicalSlotIndex] = true;
            ++allocatedHandleCount;
        }

        if (!bindExternalHandles(externalBindings)) {
            releaseOwnedPhysicalSlots();
            return false;
        }

        rebuildActiveResourceSlotMap(
            std::span<const CompiledTransientTextureBinding>{compilationResult_.textureBindings},
            textureIdentifierToSlot_);
        rebuildActiveResourceSlotMap(std::span<const CompiledTransientBufferBinding>{compilationResult_.bufferBindings},
                                     bufferIdentifierToSlot_);

        hasCompiledPlan_ = true;
        cachedTopologySignatureHash_ = topologySignatureHash;
        cachedAliasingEnabled_ = definition.enableAliasing;
        cachedAsyncComputeOverlapEnabled_ = definition.enableAsyncComputeOverlap;
        ++poolRecompilationCount_;
        if (allocatedHandleCount > 0U) {
            ++totalGpuAllocationEvents_;
        }
        refreshTelemetry(allocatedHandleCount);
        return true;
    } catch (...) {
        releaseOwnedPhysicalSlots();
        return false;
    }
}

SDL_GPUTexture* TransientGpuResourcePool::resolveTexture(std::uint32_t resourceIdentifier) const noexcept {
    const auto slotIterator = textureIdentifierToSlot_.find(resourceIdentifier);
    if (slotIterator == textureIdentifierToSlot_.end() || slotIterator->second >= physicalTextureHandles_.size()) {
        return nullptr;
    }
    return physicalTextureHandles_[slotIterator->second];
}

SDL_GPUBuffer* TransientGpuResourcePool::resolveBuffer(std::uint32_t resourceIdentifier) const noexcept {
    const auto slotIterator = bufferIdentifierToSlot_.find(resourceIdentifier);
    if (slotIterator == bufferIdentifierToSlot_.end() || slotIterator->second >= physicalBufferHandles_.size()) {
        return nullptr;
    }
    return physicalBufferHandles_[slotIterator->second];
}

} // namespace derivean::render::renderGraph
