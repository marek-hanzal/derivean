#pragma once

#include "camera/schema/CameraState.hpp"
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <SDL3/SDL_gpu.h>
#include <glm/vec4.hpp>
#include <optional>
#include <vector>

namespace derivean::render::world {

struct SurfaceDepthProjection;

struct PlanetSurfaceMap;
struct SpaceSkyLayout;

class PlanetSurfaceRenderer {
  public:
    PlanetSurfaceRenderer() = default;
    ~PlanetSurfaceRenderer();
    PlanetSurfaceRenderer(const PlanetSurfaceRenderer&) = delete;
    PlanetSurfaceRenderer& operator=(const PlanetSurfaceRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    [[nodiscard]] bool draw(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget, SDL_GPUTexture* depthTarget,
                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                            const engine::surfaceExplorer::SurfaceChunkStream& stream, double radiusMeters,
                            float aspectRatio, const SpaceSkyLayout& skyLayout,
                            const engine::surfaceExplorer::SurfaceRelief* relief = nullptr,
                            SurfaceDepthProjection* depthProjection = nullptr, bool showVoxelGrid = false);
    [[nodiscard]] bool drawNavigationGlobe(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                           const engine::camera::CameraState& camera, float aspectRatio,
                                           std::optional<SurfaceLocationMarker> playerMarker,
                                           const PlanetSurfaceMap& map,
                                           engine::camera::OrbitalDiagnosticOverlayMode mapMode, bool showRegionGrid,
                                           const SpaceSkyLayout& skyLayout);

    void finishFrameSubmission(bool wasSubmitted) noexcept {
        globeStorageBuffers_.finishSubmission(wasSubmitted);
    }

    [[nodiscard]] std::size_t visibleChunkCount() const noexcept {
        return visibleChunks_.size();
    }

  private:
    [[nodiscard]] bool uploadSurfaceGeometry(SDL_GPUCommandBuffer* commands);

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUGraphicsPipeline* surfacePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* globePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* skyPipeline_ = nullptr;
    SDL_GPUBuffer* indices_ = nullptr;
    SDL_GPUBuffer* chunks_ = nullptr;
    SDL_GPUTransferBuffer* transfer_ = nullptr;
    std::uint32_t chunkCapacityBytes_ = 0U;
    SpaceSkyTextures sky_;
    ThermalGlobeStorageBuffers globeStorageBuffers_;
    std::vector<glm::vec4> visibleChunks_;
    RegionalSurfaceGeometry regionalGeometry_;
};

} // namespace derivean::render::world
