#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/fn/BuildGlobeTileQuadtree.hpp"
#include "globe-tiles/fn/GlobeTileAtlasGpuResources.hpp"
#include "globe-tiles/fn/GlobeTileAtlasTransaction.hpp"
#include "globe-tiles/schema/BakedGlobeTileData.hpp"
#include "globe-tiles/schema/GlobeTileKey.hpp"
#include "globe-tiles/schema/GlobeTileNodeRecord.hpp"
#include "globe-tiles/schema/GlobeTileSelectionRequest.hpp"
#include "globe-tiles/service/GlobeTileBakeWorker.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <memory>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

// RAII GPU owner for the 49.6 MiB equiangular cubed-sphere quadtree tile atlas (128x128x256 RGBA8 albedo+landMask,
// 128x128x256 RGBA16F elevation+thermal+water, 2048-node quadtree storage buffer, 8-tile/frame staging buffer, and
// non-blocking background bake worker).
class GlobeTileAtlas final {
  public:
    GlobeTileAtlas() = default;
    ~GlobeTileAtlas();

    GlobeTileAtlas(const GlobeTileAtlas&) = delete;
    GlobeTileAtlas& operator=(const GlobeTileAtlas&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    // Non-blocking per-frame tile visibility selection, LRU touch, completed-tile drain, and transfer staging.
    // Returns true when uploadReadyTiles(copyPass) has texture or quadtree-node GPU copies to record.
    [[nodiscard]] bool stageFrameUpdates(const PlanetSurfaceMap* regionalMap,
                                         const GlobeTileSelectionRequest& selectionRequest);

    // Records staged tile slice and quadtree node uploads into an active SDL_GPUCopyPass (<= 8 tiles/frame).
    void uploadReadyTiles(SDL_GPUCopyPass* copyPass) noexcept;

    // Commits or rolls back the last staged frame transaction once command-buffer submission succeeds or fails.
    void finishSubmission(bool wasSubmitted);

    // Binds albedo (slot 3) and elevation/thermal/water (slot 4) Texture2DArray samplers to the fragment pass.
    void bindSamplers(SDL_GPURenderPass* renderPass) const noexcept;

    [[nodiscard]] SDL_GPUBuffer* quadtreeNodeBuffer() const noexcept {
        return gpuHandles_.quadtreeNodeBuffer;
    }

    [[nodiscard]] bool isReady() const noexcept {
        return activeAtlasAvailable_ && allRootTilesResident_ &&
               (hasValidQuadtreeOnGpu_ || pendingTransaction_.quadtreeUploadPending);
    }

    [[nodiscard]] bool hasPendingTiles() const noexcept;
    void waitForPendingTiles() noexcept;

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        const std::size_t atlasSliceCount = static_cast<std::size_t>(globeTileAtlasSliceCapacity);
        const std::size_t sliceTexelCount = static_cast<std::size_t>(globeTileTotalTexelsPerSide) *
                                            static_cast<std::size_t>(globeTileTotalTexelsPerSide);
        std::size_t totalBytes = 0U;
        if (gpuHandles_.albedoAtlasTexture != nullptr) {
            totalBytes += atlasSliceCount * sliceTexelCount * 4ULL;
        }
        if (gpuHandles_.elevationThermalAtlasTexture != nullptr) {
            totalBytes += atlasSliceCount * sliceTexelCount * 8ULL;
        }
        if (gpuHandles_.quadtreeNodeBuffer != nullptr) {
            totalBytes += static_cast<std::size_t>(globeTileQuadtreeNodeBufferBytes);
        }
        if (gpuHandles_.tileTransferBuffer != nullptr) {
            totalBytes += static_cast<std::size_t>(globeTileStagingBufferBytes);
        }
        if (gpuHandles_.nodeTransferBuffer != nullptr) {
            totalBytes += static_cast<std::size_t>(globeTileQuadtreeNodeBufferBytes);
        }
        return totalBytes;
    }

  private:
    void clearResidentState() noexcept;
    void installResidentTile(const BakedGlobeTileData& tile, std::uint32_t sliceIndex);
    [[nodiscard]] bool stageQuadtreeNodesIfDirty();

    SDL_GPUDevice* graphicsDeviceHandle_ = nullptr;
    GlobeTileAtlasGpuHandles gpuHandles_{};

    std::unique_ptr<GlobeTileBakeWorker> bakeWorker_;
    std::shared_ptr<const engine::surfaceExplorer::AuthoritativeCrustalReliefData> activeRelief_;
    std::uint64_t activeRevision_ = 0U;
    std::uint64_t activeGeneration_ = 0U;
    std::uint64_t frameCounter_ = 0U;
    bool activeAtlasAvailable_ = false;
    bool allRootTilesResident_ = false;
    bool hasValidQuadtreeOnGpu_ = false;
    bool quadtreeDirty_ = false;

    std::array<GlobeTileAtlasSliceSlot, globeTileAtlasSliceCapacity> sliceSlots_{};
    std::unordered_map<GlobeTileKey, std::uint32_t, GlobeTileKeyHash> residentSliceByKey_;
    std::deque<BakedGlobeTileData> readyToUploadQueue_;
    std::vector<GlobeTileNodeRecord> cpuQuadtreeNodes_;
    std::vector<StagedGlobeTileSliceUpload> stagedTileUploads_;
    GlobeTileAtlasPendingTransaction pendingTransaction_{};
    std::uint32_t pendingNodeUploadBytes_ = 0U;
};

} // namespace derivean::render::world
