#pragma once

#include "camera/type/Camera.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/CelestialFX.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <array>
#include <cstdint>
#include <optional>

namespace derivean::render {

// Owns GPU pipelines and per-frame state for S2 planets (Mercury..Neptune),
// periodic & long-period comets (coma + CO+ ion tail + curved dust tail), and IMO meteor showers / fireballs.
class CelestialPass {
public:
    bool init(GpuContext& gpu);
    void reset();
    void destroy(SDL_GPUDevice* device);

    // Packs planets/comets and steps statistical meteor arrivals; returns brightest fireball (if any) for sky lighting.
    std::optional<TransientSkyLight> update(const derivean::Frame& frame, float skyBrightness, float dt);

    // Draws planets, comets, and meteors additively onto the infinite sky sphere (reversed-Z depth == 0).
    void draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
              const CameraMatrices& cam, const SkyUniforms& sky, float pixelScale) const;

private:
    SDL_GPUGraphicsPipeline* planetPipeline_{};
    SDL_GPUGraphicsPipeline* cometPipeline_{};
    SDL_GPUGraphicsPipeline* meteorPipeline_{};

    MeteorFieldState meteors_{};
    std::array<PlanetGpuData, MaxPlanetsGpu> planetData_{};
    std::array<CometRibbonGpuData, MaxCometRibbonsGpu> cometData_{};
    std::array<MeteorStreakGpuData, MaxMeteorsGpu> meteorData_{};
    uint32_t planetCount_{};
    uint32_t cometCount_{};
    uint32_t meteorCount_{};
};

} // namespace derivean::render
