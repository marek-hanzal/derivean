#pragma once

#include "camera/type/Camera.hpp"
#include "clouds/fn/CloudFieldState.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"
#include "weather/fn/FlowField.hpp"

namespace derivean::render {

class VolcanicFlowPass {
public:
    bool init(const GpuContext& gpu);
    void reset();
    void destroy(SDL_GPUDevice* device);
    void sync(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, std::span<const VolcanicFlowCell> flows);
    void applyMeltGrid(SkyUniforms& sky, const CameraMatrices& camera) const;
    [[nodiscard]] std::span<const LavaLightPatch> lavaLights() const { return lavaLights_; }
    [[nodiscard]] SDL_GPUTexture* meltTexture() const noexcept { return melt_.texture ? melt_.texture : emptyMelt_; }
    void drawLava(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const CameraMatrices& camera,
                  const SkyUniforms& sky, float elapsedSec) const;
    bool drawCurrent(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu, const CameraMatrices& camera,
                     const SkyUniforms& sky, const CloudSkyGpu& cloudSky, bool cloudsActive, bool blend,
                     SDL_GPUTexture* shapes, SDL_GPUTexture* clouds, float elapsedSec) const;

private:
    struct GridGpu {
        SDL_GPUTexture* texture{};
        SDL_GPUTransferBuffer* staging{};
        uint32_t width{}, height{}, stagingCapacity{};
        Position origin{};
        glm::vec2 velocity{};
        float cell{}, low{}, depth{};
        bool clipsFootprints{};
    };
    bool uploadLava(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const SurfaceFlows& flows);
    static bool uploadGrid(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const SurfaceGrid& data, GridGpu& target);
    static void releaseGrid(SDL_GPUDevice* device, GridGpu& grid);

    SDL_GPUGraphicsPipeline* lavaPipeline_{};
    SDL_GPUGraphicsPipeline* currentPipeline_{};
    SDL_GPUGraphicsPipeline* currentBlendPipeline_{};
    SDL_GPUBuffer* lava_{};
    SDL_GPUTransferBuffer* lavaStage_{};
    SDL_GPUTexture* emptyMelt_{};
    uint32_t lavaCapacity_{}, lavaCount_{};
    Position lavaOrigin_{};
    GridGpu current_, melt_;
    std::vector<VolcanicFlowCell> previous_;
    std::vector<LavaLightPatch> lavaLights_;
};

} // namespace derivean::render
