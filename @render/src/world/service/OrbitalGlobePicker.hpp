#pragma once

#include "world/schema/OrbitalGlobeDepthFrame.hpp"
#include "world/schema/OrbitalGlobePickResult.hpp"

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::world {

// Owns one in-flight depth sample. A fence protects the download buffer and retained projection.
class OrbitalGlobePicker {
  public:
    OrbitalGlobePicker() = default;
    ~OrbitalGlobePicker();
    OrbitalGlobePicker(const OrbitalGlobePicker&) = delete;
    OrbitalGlobePicker& operator=(const OrbitalGlobePicker&) = delete;

    bool initialize(const device::GraphicsDevice& graphicsDevice);
    void shutdown() noexcept;
    [[nodiscard]] bool submit(const OrbitalGlobeDepthFrame& frame, glm::vec2 normalizedPointer);
    [[nodiscard]] std::optional<OrbitalGlobePickResult> poll();

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* pipeline_ = nullptr;
    SDL_GPUSampler* sampler_ = nullptr;
    SDL_GPUBuffer* sampleBuffer_ = nullptr;
    SDL_GPUTransferBuffer* downloadBuffer_ = nullptr;
    SDL_GPUFence* fence_ = nullptr;
    glm::dvec2 normalizedPixelCenter_{};
    glm::dmat4 inverseViewProjection_{1.0};
};

} // namespace derivean::render::world
