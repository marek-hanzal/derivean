#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "procedural-pbr-cache/fn/DeriveMaterialSurfaceRecipes.hpp"
#include "procedural-pbr-cache/fn/ProceduralPbrLruOperations.hpp"
#include "procedural-pbr-cache/fn/QuantizeMaterialSurfaceRecipeKey.hpp"

#include <algorithm>
#include <array>
#include <chrono>

namespace derivean::render::proceduralPbrCache {

ProceduralPbrTextureCache::~ProceduralPbrTextureCache() {
    release();
}

bool ProceduralPbrTextureCache::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr || !detail::initializeProceduralPbrGpuResources(graphicsDevice, resources_)) {
        release();
        return false;
    }
    resetProceduralPbrCacheState(state_);
    activeUniforms_ = buildProceduralPbrCacheUniforms(state_);
    lastBakeEncodeMilliseconds_ = 0.0;
    lastBakedSlotCount_ = 0U;
    return true;
}

void ProceduralPbrTextureCache::release() noexcept {
    detail::releaseProceduralPbrGpuResources(device_, resources_);
    resetProceduralPbrCacheState(state_);
    activeUniforms_ = {};
    device_ = nullptr;
    lastBakeEncodeMilliseconds_ = 0.0;
    lastBakedSlotCount_ = 0U;
}

bool ProceduralPbrTextureCache::drainDirtySlotQueue(SDL_GPUCommandBuffer* commandBuffer,
                                                    std::uint32_t maximumSlotsToBake) noexcept {
    lastBakeEncodeMilliseconds_ = 0.0;
    lastBakedSlotCount_ = 0U;
    if (commandBuffer == nullptr || state_.dirtySlotCount == 0U || maximumSlotsToBake == 0U) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    const std::uint32_t bakeLimit = std::min(state_.dirtySlotCount, maximumSlotsToBake);
    std::uint32_t remainingCount = 0U;
    std::array<std::uint32_t, proceduralPbrSlotCapacity> remainingQueue{};

    for (std::uint32_t queueIndex = 0U; queueIndex < state_.dirtySlotCount; ++queueIndex) {
        const std::uint32_t slotIndex = state_.dirtySlotQueue[queueIndex];
        if (slotIndex >= proceduralPbrSlotCapacity || !state_.slots[slotIndex].occupied) {
            continue;
        }
        ProceduralPbrSlotEntry& entry = state_.slots[slotIndex];
        if (entry.bakedOnGpu || entry.pendingSubmission) {
            continue;
        }
        if (lastBakedSlotCount_ < bakeLimit) {
            const ProceduralPbrBakeUniforms bakeUniforms = buildProceduralPbrBakeUniforms(entry.recipe);
            if (!detail::recordSingleProceduralPbrSlotBakeAndMipChain(commandBuffer, resources_, slotIndex,
                                                                      bakeUniforms)) {
                return false;
            }
            entry.pendingSubmission = true;
            ++lastBakedSlotCount_;
        } else if (remainingCount < proceduralPbrSlotCapacity) {
            remainingQueue[remainingCount++] = slotIndex;
        }
    }

    state_.dirtySlotQueue = remainingQueue;
    state_.dirtySlotCount = remainingCount;
    lastBakeEncodeMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool ProceduralPbrTextureCache::prepareFrame(SDL_GPUCommandBuffer* commandBuffer,
                                             const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                             double planetRadiusMeters,
                                             const engine::surfaceExplorer::SurfaceRelief* relief,
                                             const world::PlanetSurfaceUniforms& surfaceUniforms,
                                             bool allowProgressiveStreaming) noexcept {
    if (device_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    const RegionalSurfaceModulationContext region =
        sampleRegionalSurfaceModulationContext(explorer, planetRadiusMeters, relief, surfaceUniforms);
    const std::array<MaterialSurfaceRecipe, proceduralPbrMatterClassCount> recipes =
        deriveRegionalMaterialSurfaceRecipes(region);

    for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrMatterClassCount; ++rowIndex) {
        const ProceduralPbrSlotAllocationResult allocation =
            touchOrAllocateProceduralPbrSlot(state_, recipes[rowIndex]);
        state_.activeMatterClassSlots[rowIndex] = allocation.slotIndex;
        state_.activeMatterClassRecipes[rowIndex] = recipes[rowIndex];
    }

    // Warm all 13 canonical matter classes on the very first cold frame (~3 ms once) so frame 1 is 100% converged;
    // cap subsequent regional/weather shifts during progressive streaming to keep frame times completely stutter-free.
    const bool coldCacheInitialization = state_.totalBakeCount == 0U;
    const std::uint32_t bakeBudget = (!allowProgressiveStreaming || coldCacheInitialization)
                                         ? proceduralPbrSlotCapacity
                                         : proceduralPbrMaximumProgressiveBakesPerFrame;
    if (!drainDirtySlotQueue(commandBuffer, bakeBudget)) {
        return false;
    }
    activeUniforms_ = buildProceduralPbrCacheUniforms(state_);
    return true;
}

bool ProceduralPbrTextureCache::requestAndBakeRecipeSlot(SDL_GPUCommandBuffer* commandBuffer,
                                                         const MaterialSurfaceRecipe& recipe,
                                                         std::uint32_t& slotIndexOut) noexcept {
    slotIndexOut = proceduralPbrInvalidSlotIndex;
    if (device_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    const ProceduralPbrSlotAllocationResult allocation = touchOrAllocateProceduralPbrSlot(state_, recipe);
    slotIndexOut = allocation.slotIndex;
    if (allocation.slotIndex >= proceduralPbrSlotCapacity) {
        return false;
    }
    if (!drainDirtySlotQueue(commandBuffer, proceduralPbrSlotCapacity)) {
        return false;
    }
    activeUniforms_ = buildProceduralPbrCacheUniforms(state_);
    return true;
}

void ProceduralPbrTextureCache::finishSubmission(bool wasSubmitted) noexcept {
    finalizeProceduralPbrPendingSubmissions(state_, wasSubmitted);
    activeUniforms_ = buildProceduralPbrCacheUniforms(state_);
}

void ProceduralPbrTextureCache::bindFragmentSamplers(SDL_GPURenderPass* renderPass,
                                                     std::uint32_t firstSamplerSlot) const noexcept {
    if (renderPass == nullptr || resources_.albedoHeightArrayTexture == nullptr ||
        resources_.normalRoughnessOcclusionArrayTexture == nullptr ||
        resources_.trilinearAnisotropicRepeatSampler == nullptr) {
        return;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 2U> bindings{{
        {resources_.albedoHeightArrayTexture, resources_.trilinearAnisotropicRepeatSampler},
        {resources_.normalRoughnessOcclusionArrayTexture, resources_.trilinearAnisotropicRepeatSampler},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, firstSamplerSlot, bindings.data(), 2U);
}

} // namespace derivean::render::proceduralPbrCache
