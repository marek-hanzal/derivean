#pragma once

#include "planet-surface-picking/schema/SurfaceDepthProjection.hpp"
#include "world/service/OrbitalGlobePicker.hpp"

#include <cstdint>
#include <memory>

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::application {

// Keep the presented and in-flight frames separate. A later draw may precede the GPU readback.
class SurfaceTeleport {
  public:
    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice);
    void rememberPresentedDepth(SDL_GPUTexture* depth, glm::uvec2 sizePixels,
                                const render::world::SurfaceDepthProjection& projection,
                                const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                std::uint64_t worldRunIdentifier,
                                const std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief>& relief) noexcept;
    void request();

    [[nodiscard]] bool pending() const noexcept {
        return requestedRelief_ != nullptr;
    }

    void cancel() noexcept;
    [[nodiscard]] bool applyCompleted(engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                      std::uint64_t currentWorldRunIdentifier,
                                      const engine::surfaceExplorer::SurfaceRelief& currentRelief);

  private:
    render::world::OrbitalGlobePicker picker_;
    SDL_GPUTexture* presentedDepth_ = nullptr;
    glm::uvec2 sizePixels_{};
    glm::dmat4 cameraRelativeToPlanet_{1.0};
    glm::mat4 cameraRelativeViewProjection_{1.0f};
    std::uint64_t presentedWorldRunIdentifier_ = 0U;
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> presentedRelief_;
    std::uint64_t requestedWorldRunIdentifier_ = 0U;
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> requestedRelief_;
};

} // namespace derivean::application
