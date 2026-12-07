#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::world {
struct SimulationWorldState;
}
namespace derivean::render::device {
class GraphicsDevice;
}
namespace derivean::render::simulation {
class GpuSimulationEngine;
}
namespace derivean::render::world {
class WorldRenderer;
}

namespace derivean::application::test {

class OrbitalFrameCapture {
public:
    OrbitalFrameCapture(const render::device::GraphicsDevice& graphicsDevice, std::uint32_t width, std::uint32_t height);
    ~OrbitalFrameCapture();

    OrbitalFrameCapture(const OrbitalFrameCapture&) = delete;
    OrbitalFrameCapture& operator=(const OrbitalFrameCapture&) = delete;

    bool isReady() const noexcept;
    bool capture(
        const render::world::WorldRenderer& renderer,
        const render::simulation::GpuSimulationEngine& simulation,
        const engine::world::SimulationWorldState& world,
        const glm::vec3& shadingDirection,
        float displayPixelScale,
        std::vector<std::uint8_t>& image
    ) const;

private:
    SDL_GPUDevice* device_;
    std::uint32_t width_;
    std::uint32_t height_;
    SDL_GPUTexture* colorTexture_ = nullptr;
    SDL_GPUTexture* depthTexture_ = nullptr;
    SDL_GPUTransferBuffer* downloadBuffer_ = nullptr;
};

} // namespace derivean::application::test
