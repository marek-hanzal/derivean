#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/schema/VectorOverlayMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "globe-tiles/schema/GlobeTileSelectionRequest.hpp"
#include "globe-tiles/service/GlobeTileAtlas.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "thermal-globe/schema/GlobeCellVisualRecord.hpp"
#include "thermal-globe/schema/GlobeEdgeOverlayRecord.hpp"
#include "thermal-globe/schema/ResizableStorageBuffer.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <vector>

namespace derivean::render::world {

// RAII owner for read-only fragment storage buffers backing arbitrary-resolution SCVT globe
// rendering: static topology (cells, Delaunay triangles, icosahedral hierarchy) and dynamic
// per-step visual fields (matte albedo+temperature or diagnostic colors, vectors, edge overlays).
class ThermalGlobeStorageBuffers {
  public:
    ThermalGlobeStorageBuffers() = default;
    ~ThermalGlobeStorageBuffers();

    ThermalGlobeStorageBuffers(const ThermalGlobeStorageBuffers&) = delete;
    ThermalGlobeStorageBuffers& operator=(const ThermalGlobeStorageBuffers&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareForMap(SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfaceMap* regionalMap,
                                     engine::camera::OrbitalDiagnosticOverlayMode mapMode,
                                     engine::camera::VectorOverlayMode vectorOverlayMode, bool showEdgeOverlay,
                                     const GlobeTileSelectionRequest* tileSelectionRequest = nullptr);

    void finishSubmission(bool wasSubmitted);
    void bind(SDL_GPURenderPass* renderPass) const noexcept;
    void bindTileAtlasSamplers(SDL_GPURenderPass* renderPass) const noexcept;
    [[nodiscard]] bool isTileAtlasReady() const noexcept;
    [[nodiscard]] bool hasPendingGlobeTiles() const noexcept;
    void waitForPendingGlobeTiles() noexcept;
    [[nodiscard]] float resolveAdaptedOrbitalExposure(float targetExposureScale, std::uint64_t mapIdentity,
                                                      std::uint64_t visualRevision, bool flatMapEnabled,
                                                      bool daylightEnabled, bool diagnosticOverlayActive) noexcept;

    [[nodiscard]] const std::array<glm::uvec4, 5U>& rootHierarchyNodeIndices() const noexcept {
        return hasPendingTopologyUpload_ ? pendingRootHierarchyNodeIndices_ : rootHierarchyNodeIndices_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        const auto storagePairBytes = [](const ResizableStorageBuffer& storage) noexcept -> std::size_t {
            return (storage.buffer != nullptr ? static_cast<std::size_t>(storage.capacityBytes) : 0U) +
                   (storage.transfer != nullptr ? static_cast<std::size_t>(storage.capacityBytes) : 0U);
        };
        return storagePairBytes(cellTopology_) + storagePairBytes(delaunayTriangles_) +
               storagePairBytes(hierarchyNodes_) + storagePairBytes(cellVisuals_) + storagePairBytes(edgeOverlays_) +
               globeTileAtlas_.allocatedGpuBytes();
    }

  private:
    SDL_GPUDevice* graphicsDeviceHandle_ = nullptr;
    ResizableStorageBuffer cellTopology_{};
    ResizableStorageBuffer delaunayTriangles_{};
    ResizableStorageBuffer hierarchyNodes_{};
    ResizableStorageBuffer cellVisuals_{};
    ResizableStorageBuffer edgeOverlays_{};
    GlobeTileAtlas globeTileAtlas_{};

    std::shared_ptr<const derivean::world::voronoiSphere::VoronoiSphereGrid> uploadedGrid_;
    std::array<glm::uvec4, 5U> rootHierarchyNodeIndices_{};
    std::uint64_t uploadedVisualRevision_ = 0U;
    std::uint64_t uploadedBuildSerial_ = 0U;
    engine::camera::OrbitalDiagnosticOverlayMode uploadedMapMode_ =
        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    engine::camera::VectorOverlayMode uploadedVectorOverlayMode_ = engine::camera::VectorOverlayMode::None;
    bool uploadedEdgeOverlay_ = false;
    bool hasUploadedVisuals_ = false;

    std::shared_ptr<const derivean::world::voronoiSphere::VoronoiSphereGrid> pendingGrid_;
    std::array<glm::uvec4, 5U> pendingRootHierarchyNodeIndices_{};
    std::uint64_t pendingVisualRevision_ = 0U;
    std::uint64_t pendingBuildSerial_ = 0U;
    engine::camera::OrbitalDiagnosticOverlayMode pendingMapMode_ =
        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    engine::camera::VectorOverlayMode pendingVectorOverlayMode_ = engine::camera::VectorOverlayMode::None;
    bool pendingEdgeOverlay_ = false;
    bool hasPendingTopologyUpload_ = false;
    bool hasPendingUpload_ = false;

    std::vector<GlobeCellVisualRecord> scratchCellVisuals_;
    std::vector<GlobeEdgeOverlayRecord> scratchEdgeOverlays_;

    CameraExposureAdaptationState exposureAdaptationState_{};
    std::chrono::steady_clock::time_point lastExposureFrameTimestamp_{};
    bool hasExposureTimestamp_ = false;
    bool lastExposureFlatMapEnabled_ = false;
    bool lastExposureDiagnosticOverlayActive_ = false;
};

} // namespace derivean::render::world
