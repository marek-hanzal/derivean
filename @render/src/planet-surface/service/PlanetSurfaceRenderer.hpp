#pragma once

#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

struct SpaceSkyLayout;

struct PlanetSurfaceDrawOptions {
    bool showVoxelGrid = false;
    bool unlitDaylightOverride = false;
    SurfaceFlashlightMode flashlightMode = SurfaceFlashlightMode::Off;
    float surfaceAtmosphericPressureScale = 0.0f;
    float atmosphericScaleHeightMeters = 8400.0f;
    std::optional<SDL_Rect> viewport{};
};

class PlanetSurfaceRenderer {
  public:
    PlanetSurfaceRenderer() = default;
    ~PlanetSurfaceRenderer();
    PlanetSurfaceRenderer(const PlanetSurfaceRenderer&) = delete;
    PlanetSurfaceRenderer& operator=(const PlanetSurfaceRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget, SDL_GPUTexture* depthTarget,
                            const SpaceSkyTextures& skyTextures,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceChunkStream& stream, double radiusMeters,
                            float aspectRatio, const SpaceSkyLayout& skyLayout,
                            const engine::surfaceExplorer::SurfaceRelief* relief = nullptr,
                            const PlanetSurfaceDrawOptions& options = {});

    [[nodiscard]] std::size_t visibleChunkCount() const noexcept {
        return visibleChunks_.size();
    }

    [[nodiscard]] std::uint32_t mixedChunkCount() const noexcept {
        return regionalGeometry_.mixedChunkCount;
    }

    [[nodiscard]] std::uint32_t wallCount() const noexcept {
        return regionalGeometry_.wallCount;
    }

  private:
    [[nodiscard]] bool uploadSurfaceGeometry(SDL_GPUCommandBuffer* commands);

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* surfacePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* skyPipeline_ = nullptr;
    SDL_GPUBuffer* indices_ = nullptr;
    SDL_GPUBuffer* chunks_ = nullptr;
    SDL_GPUTransferBuffer* transfer_ = nullptr;
    std::uint32_t chunkCapacityBytes_ = 0U;
    std::unique_ptr<engine::WorkQueue> workQueue_;
    std::vector<glm::vec4> visibleChunks_;
    std::vector<RegionalSurfaceGeometry> scratchBatches_;
    RegionalSurfaceGeometry regionalGeometry_;
};

} // namespace world
} // namespace derivean::render
