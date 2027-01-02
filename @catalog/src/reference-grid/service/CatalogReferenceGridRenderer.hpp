#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "reference-grid/schema/CatalogReferenceGridUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <string>

namespace derivean::catalog {

// Lightweight depth-free fullscreen overlay renderer for the flat hierarchical halving scale-reference grid.
class CatalogReferenceGridRenderer {
  public:
    CatalogReferenceGridRenderer() = default;
    ~CatalogReferenceGridRenderer();

    CatalogReferenceGridRenderer(const CatalogReferenceGridRenderer&) = delete;
    CatalogReferenceGridRenderer& operator=(const CatalogReferenceGridRenderer&) = delete;

    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice, std::string& errorMessageOut);
    void shutdown() noexcept;

    [[nodiscard]] bool recordOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture,
                                     const CatalogReferenceGridUniforms& referenceGridUniforms,
                                     SDL_Rect viewportRectangle) const;

  private:
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUGraphicsPipeline* overlayPipeline_ = nullptr;
};

} // namespace derivean::catalog
