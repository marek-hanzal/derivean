#pragma once

#include "planet-surface-picking/schema/SurfaceDepthProjection.hpp"
#include "world/service/OrbitalGlobePicker.hpp"

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
}

namespace derivean::application {

// Retains the projection of the presented surface while the GPU reads the crosshair pixel.
class SurfaceTeleport {
  public:
    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice);
    void rememberPresentedDepth(SDL_GPUTexture* depth, glm::uvec2 sizePixels,
                                const render::world::SurfaceDepthProjection& projection,
                                const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters) noexcept;
    void request();
    void cancel() noexcept;
    void applyCompleted(engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters);

  private:
    render::world::OrbitalGlobePicker picker_;
    SDL_GPUTexture* presentedDepth_ = nullptr;
    glm::uvec2 sizePixels_{};
    glm::dmat4 cameraRelativeToPlanet_{1.0};
    glm::mat4 cameraRelativeViewProjection_{1.0f};
    bool awaitingDestination_ = false;
};

} // namespace derivean::application
