#pragma once

#include "contact-shadows/constant/ContactShadowsConstants.hpp"
#include "contact-shadows/schema/ContactShadowsUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {
struct PlanetSurfaceUniforms;
}

namespace contactShadows {

// RAII owner for the full-resolution R8G8B8A8_UNORM Screen-Space Contact Shadows + Bent Normals compute pass.
class ContactShadowsRenderer final {
  public:
    ContactShadowsRenderer() = default;
    ~ContactShadowsRenderer();

    ContactShadowsRenderer(const ContactShadowsRenderer&) = delete;
    ContactShadowsRenderer& operator=(const ContactShadowsRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool ensureResources(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;

    [[nodiscard]] bool prepareForComputeDispatch(
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const world::PlanetSurfaceUniforms& surfaceUniforms, bool enableContactShadows, bool enableBentNormals,
        ContactShadowsUniforms& contactUniformsOut) noexcept;

    void dispatchIntoComputePass(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePass* computePass,
                                 SDL_GPUBuffer* visibilityDepthBuffer, SDL_GPUBuffer* resolvedSurfaceBuffer,
                                 const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                 const ContactShadowsUniforms& contactUniforms) const noexcept;

    [[nodiscard]] bool recordPass(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer,
                                  SDL_GPUBuffer* resolvedSurfaceBuffer,
                                  const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
                                  const world::PlanetSurfaceUniforms& surfaceUniforms, bool enableContactShadows = true,
                                  bool enableBentNormals = true) noexcept;

    [[nodiscard]] bool recordPassWithUniforms(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* visibilityDepthBuffer, SDL_GPUBuffer* resolvedSurfaceBuffer,
        const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
        const ContactShadowsUniforms& contactUniforms) noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && computePipeline_ != nullptr;
    }

    [[nodiscard]] SDL_GPUTexture* outputTexture() const noexcept {
        return outputTexture_;
    }

    [[nodiscard]] std::uint32_t widthPixels() const noexcept {
        return widthPixels_;
    }

    [[nodiscard]] std::uint32_t heightPixels() const noexcept {
        return heightPixels_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return outputTexture_ != nullptr
                   ? static_cast<std::size_t>(widthPixels_) * static_cast<std::size_t>(heightPixels_) *
                         contactShadowTextureBytesPerTexel
                   : 0U;
    }

  private:
    void releaseTargetTexture() noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* computePipeline_ = nullptr;
    SDL_GPUTexture* outputTexture_ = nullptr;
    std::uint32_t widthPixels_ = 0U;
    std::uint32_t heightPixels_ = 0U;
};

} // namespace contactShadows
} // namespace derivean::render
