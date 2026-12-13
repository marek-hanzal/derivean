#pragma once

#include "planet-surface-picking/schema/SurfaceDepthProjection.hpp"
#include "world/service/OrbitalGlobePicker.hpp"

#include <cstdint>

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
}

namespace derivean::application {

// Retains the projection and snapshot identity of the presented surface while the GPU reads the crosshair pixel.
class SurfaceTeleport {
  public:
    [[nodiscard]] bool initialize(const render::device::GraphicsDevice& graphicsDevice);
    void rememberPresentedDepth(SDL_GPUTexture* depth, glm::uvec2 sizePixels,
                                const render::world::SurfaceDepthProjection& projection,
                                const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                std::uint64_t worldRunIdentifier = 0U, std::uint64_t reliefRevision = 0U) noexcept;
    void request();

    [[nodiscard]] bool pending() const noexcept {
        return awaitingDestination_;
    }

    void cancel() noexcept;
    [[nodiscard]] bool applyCompleted(engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                      std::uint64_t currentWorldRunIdentifier = 0U,
                                      std::uint64_t currentReliefRevision = 0U);

  private:
    render::world::OrbitalGlobePicker picker_;
    SDL_GPUTexture* presentedDepth_ = nullptr;
    glm::uvec2 sizePixels_{};
    glm::dmat4 cameraRelativeToPlanet_{1.0};
    glm::mat4 cameraRelativeViewProjection_{1.0f};
    std::uint64_t presentedWorldRunIdentifier_ = 0U;
    std::uint64_t presentedReliefRevision_ = 0U;
    std::uint64_t requestedWorldRunIdentifier_ = 0U;
    std::uint64_t requestedReliefRevision_ = 0U;
    bool awaitingDestination_ = false;
};

} // namespace derivean::application
