#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "procedural-pbr-cache/fn/ProceduralPbrGpuResources.hpp"
#include "procedural-pbr-cache/schema/MaterialSurfaceRecipe.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrCacheState.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrCacheUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace proceduralPbrCache {

// RAII GPU service owning the <= 64 MB on-demand LRU pool of 22 seamless 512x512 full-mip procedural PBR texture sets
// (Albedo+Height and Toksvig-filtered Normal+Roughness+AO) baked on demand from continuous physical
// MaterialSurfaceRecipes.
class ProceduralPbrTextureCache final {
  public:
    ProceduralPbrTextureCache() = default;
    ~ProceduralPbrTextureCache();
    ProceduralPbrTextureCache(const ProceduralPbrTextureCache&) = delete;
    ProceduralPbrTextureCache& operator=(const ProceduralPbrTextureCache&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareFrame(SDL_GPUCommandBuffer* commandBuffer,
                                    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
                                    const engine::surfaceExplorer::SurfaceRelief* relief,
                                    const world::PlanetSurfaceUniforms& surfaceUniforms, bool allowProgressiveStreaming,
                                    std::uint32_t prioritizedMatterClassMask = 0U) noexcept;

    [[nodiscard]] std::uint32_t lastActiveMatterClassMask() const noexcept {
        return lastActiveMatterClassMask_;
    }

    // Allocates or touches an LRU slot for an arbitrary continuous recipe and bakes it immediately if dirty.
    [[nodiscard]] bool requestAndBakeRecipeSlot(SDL_GPUCommandBuffer* commandBuffer,
                                                const MaterialSurfaceRecipe& recipe,
                                                std::uint32_t& slotIndexOut) noexcept;

    void finishSubmission(bool wasSubmitted) noexcept;

    void bindFragmentSamplers(SDL_GPURenderPass* renderPass, std::uint32_t firstSamplerSlot) const noexcept;

    [[nodiscard]] const ProceduralPbrCacheUniforms& cacheUniforms() const noexcept {
        return activeUniforms_;
    }

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && resources_.albedoHeightArrayTexture != nullptr;
    }

    [[nodiscard]] bool hasPendingProgressiveBakes() const noexcept {
        return state_.dirtySlotCount > 0U || state_.pendingProgressiveRowCount > 0U;
    }

    [[nodiscard]] SDL_GPUTexture* albedoHeightArrayTexture() const noexcept {
        return resources_.albedoHeightArrayTexture;
    }

    [[nodiscard]] SDL_GPUTexture* normalRoughnessOcclusionArrayTexture() const noexcept {
        return resources_.normalRoughnessOcclusionArrayTexture;
    }

    [[nodiscard]] SDL_GPUSampler* trilinearAnisotropicSampler() const noexcept {
        return resources_.trilinearAnisotropicRepeatSampler;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes;
    }

    [[nodiscard]] double lastBakeEncodeMilliseconds() const noexcept {
        return lastBakeEncodeMilliseconds_;
    }

    [[nodiscard]] std::uint32_t lastBakedSlotCount() const noexcept {
        return lastBakedSlotCount_;
    }

    [[nodiscard]] std::uint64_t totalBakeCount() const noexcept {
        return state_.totalBakeCount;
    }

    // Effective bake generation visible on GPU in the current command buffer (committed bakes plus slots staged for
    // submission earlier in this frame), preventing downstream caches from spuriously invalidating one frame late.
    [[nodiscard]] std::uint64_t effectiveBakeCount() const noexcept {
        std::uint64_t pendingBakeCount = 0U;
        for (const ProceduralPbrSlotEntry& entry : state_.slots) {
            if (entry.pendingSubmission) {
                ++pendingBakeCount;
            }
        }
        return state_.totalBakeCount + pendingBakeCount;
    }

    [[nodiscard]] std::uint64_t cacheHitCount() const noexcept {
        return state_.cacheHitCount;
    }

    [[nodiscard]] std::uint64_t cacheMissCount() const noexcept {
        return state_.cacheMissCount;
    }

    [[nodiscard]] std::uint64_t evictionCount() const noexcept {
        return state_.evictionCount;
    }

  private:
    [[nodiscard]] bool drainDirtySlotQueue(SDL_GPUCommandBuffer* commandBuffer,
                                           std::uint32_t maximumSlotsToBake) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    detail::ProceduralPbrGpuResourceBundle resources_{};
    ProceduralPbrCacheState state_{};
    ProceduralPbrCacheUniforms activeUniforms_{};
    double lastBakeEncodeMilliseconds_ = 0.0;
    std::uint32_t lastBakedSlotCount_ = 0U;
    std::uint32_t lastActiveMatterClassMask_ = 0U;
};

} // namespace proceduralPbrCache
} // namespace derivean::render
