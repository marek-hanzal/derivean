#include "globe-tiles/service/GlobeTileAtlas.hpp"

#include "globe-tiles/fn/BuildGlobeTileQuadtree.hpp"
#include "globe-tiles/fn/SelectVisibleGlobeTiles.hpp"

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <limits>
#include <utility>

namespace derivean::render::world {

GlobeTileAtlas::~GlobeTileAtlas() {
    release();
}

bool GlobeTileAtlas::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (graphicsDeviceHandle_ != nullptr) {
        return true;
    }
    graphicsDeviceHandle_ = graphicsDevice.deviceHandle();
    if (graphicsDeviceHandle_ == nullptr) {
        return SDL_SetError("GlobeTileAtlas requires an initialized graphics device");
    }
    cpuQuadtreeNodes_.assign(globeTileCubeFaceCount, GlobeTileNodeRecord{});
    if (!initializeGlobeTileAtlasGpuHandles(graphicsDeviceHandle_, cpuQuadtreeNodes_, gpuHandles_)) {
        graphicsDeviceHandle_ = nullptr;
        return false;
    }
    bakeWorker_ = std::make_unique<GlobeTileBakeWorker>();
    return true;
}

void GlobeTileAtlas::release() noexcept {
    bakeWorker_.reset();
    if (graphicsDeviceHandle_ != nullptr) {
        releaseGlobeTileAtlasGpuHandles(graphicsDeviceHandle_, gpuHandles_);
        graphicsDeviceHandle_ = nullptr;
    }
    clearResidentState();
    activeRelief_.reset();
    activeRevision_ = 0U;
    activeGeneration_ = 0U;
    activeAtlasAvailable_ = false;
}

void GlobeTileAtlas::clearResidentState() noexcept {
    for (GlobeTileAtlasSliceSlot& slot : sliceSlots_) {
        slot = {};
    }
    residentSliceByKey_.clear();
    readyToUploadQueue_.clear();
    stagedTileUploads_.clear();
    pendingNodeUploadBytes_ = 0U;
    allRootTilesResident_ = false;
    quadtreeDirty_ = false;
}

void GlobeTileAtlas::installResidentTile(const BakedGlobeTileData& tile, std::uint32_t sliceIndex) {
    if (sliceSlots_[sliceIndex].occupied && !(sliceSlots_[sliceIndex].key == tile.key)) {
        residentSliceByKey_.erase(sliceSlots_[sliceIndex].key);
    }
    sliceSlots_[sliceIndex] = GlobeTileAtlasSliceSlot{
        .key = tile.key,
        .lastUsedFrame = frameCounter_,
        .baseElevationMeters = tile.baseElevationMeters,
        .texelSpacingMeters = tile.texelSpacingMeters,
        .occupied = true,
    };
    residentSliceByKey_[tile.key] = sliceIndex;
    quadtreeDirty_ = true;
}

void GlobeTileAtlas::stageQuadtreeNodesIfDirty() noexcept {
    if (!quadtreeDirty_) {
        return;
    }
    std::vector<ResidentGlobeTileMetadata> residentMetadata;
    residentMetadata.reserve(residentSliceByKey_.size());
    for (std::uint32_t sliceIndex = 0U; sliceIndex < globeTileAtlasSliceCapacity; ++sliceIndex) {
        if (sliceSlots_[sliceIndex].occupied) {
            residentMetadata.push_back({sliceSlots_[sliceIndex].key, sliceIndex,
                                        sliceSlots_[sliceIndex].baseElevationMeters,
                                        sliceSlots_[sliceIndex].texelSpacingMeters});
        }
    }
    rebuildGlobeTileQuadtreeNodes(residentMetadata, cpuQuadtreeNodes_);
    const std::uint32_t nodeBytes = static_cast<std::uint32_t>(cpuQuadtreeNodes_.size() * sizeof(GlobeTileNodeRecord));
    void* mappedNodes = SDL_MapGPUTransferBuffer(graphicsDeviceHandle_, gpuHandles_.nodeTransferBuffer, true);
    if (mappedNodes != nullptr) {
        std::memcpy(mappedNodes, cpuQuadtreeNodes_.data(), nodeBytes);
        SDL_UnmapGPUTransferBuffer(graphicsDeviceHandle_, gpuHandles_.nodeTransferBuffer);
        pendingNodeUploadBytes_ = nodeBytes;
        quadtreeDirty_ = false;
    }
}

bool GlobeTileAtlas::stageFrameUpdates(const PlanetSurfaceMap* regionalMap,
                                       const GlobeTileSelectionRequest& selectionRequest) {
    stagedTileUploads_.clear();
    pendingNodeUploadBytes_ = 0U;
    if (graphicsDeviceHandle_ == nullptr || !bakeWorker_) {
        return false;
    }
    const bool hasValidRelief = regionalMap != nullptr && regionalMap->authoritativeRelief != nullptr &&
                                regionalMap->authoritativeRelief->surfaceGrid != nullptr &&
                                regionalMap->authoritativeRelief->surfaceGrid->totalCellCount > 0U;
    if (!hasValidRelief) {
        if (activeAtlasAvailable_) {
            clearResidentState();
            activeRelief_.reset();
            activeRevision_ = 0U;
            activeGeneration_ = bakeWorker_->resetForRelief(nullptr, 0U, 6.371e6);
            activeAtlasAvailable_ = false;
        }
        return false;
    }
    if (activeRelief_ != regionalMap->authoritativeRelief || activeRevision_ != regionalMap->visualRevision) {
        clearResidentState();
        activeRelief_ = regionalMap->authoritativeRelief;
        activeRevision_ = regionalMap->visualRevision;
        activeAtlasAvailable_ = true;
        activeGeneration_ =
            bakeWorker_->resetForRelief(activeRelief_, activeRevision_, regionalMap->meanSurfaceRadiusMeters);
    }

    ++frameCounter_;
    const std::vector<SelectedGlobeTile> selectedTiles = selectVisibleGlobeTiles(selectionRequest);
    for (const SelectedGlobeTile& selected : selectedTiles) {
        for (GlobeTileKey cursor = selected.key;;) {
            if (const auto found = residentSliceByKey_.find(cursor); found != residentSliceByKey_.end()) {
                sliceSlots_[found->second].lastUsedFrame = frameCounter_;
            }
            if (cursor.levelOfDetail == 0U) {
                break;
            }
            cursor = makeParentGlobeTileKey(cursor);
        }
    }

    const auto isTileQueued = [&](const GlobeTileKey& key) noexcept {
        return std::any_of(readyToUploadQueue_.begin(), readyToUploadQueue_.end(),
                           [&](const BakedGlobeTileData& queued) noexcept {
                               return queued.key == key;
                           });
    };
    for (BakedGlobeTileData& tile : bakeWorker_->drainCompleted(activeGeneration_)) {
        if (!residentSliceByKey_.contains(tile.key) && !isTileQueued(tile.key)) {
            if (tile.key.levelOfDetail == 0U) {
                readyToUploadQueue_.push_front(std::move(tile));
            } else {
                readyToUploadQueue_.push_back(std::move(tile));
            }
        }
    }

    std::vector<GlobeTileKey> missingKeys;
    missingKeys.reserve(selectedTiles.size());
    for (const SelectedGlobeTile& selected : selectedTiles) {
        if (!residentSliceByKey_.contains(selected.key) && !isTileQueued(selected.key)) {
            missingKeys.push_back(selected.key);
        }
    }
    bakeWorker_->replacePendingQueue(activeGeneration_, missingKeys);

    std::vector<BakedGlobeTileData> batchToUpload;
    std::vector<StagedGlobeTileSliceUpload> candidateUploads;
    std::array<bool, globeTileAtlasSliceCapacity> reservedInBatch{};
    while (!readyToUploadQueue_.empty() && batchToUpload.size() < globeTileMaximumUploadsPerFrame) {
        BakedGlobeTileData candidate = std::move(readyToUploadQueue_.front());
        readyToUploadQueue_.pop_front();
        std::uint32_t sliceIndex = 0U;
        if (!selectAvailableGlobeTileAtlasSlice(candidate.key, sliceSlots_, residentSliceByKey_, reservedInBatch,
                                                frameCounter_, sliceIndex)) {
            readyToUploadQueue_.push_front(std::move(candidate));
            break;
        }
        reservedInBatch[sliceIndex] = true;
        const std::uint32_t baseOffset =
            static_cast<std::uint32_t>(batchToUpload.size()) * globeTileTotalTransferSliceBytes;
        candidateUploads.push_back({sliceIndex, baseOffset, baseOffset + globeTileAlbedoSliceBytes});
        batchToUpload.push_back(std::move(candidate));
    }

    if (!batchToUpload.empty()) {
        if (stageGlobeTileSlicesIntoTransferBuffer(graphicsDeviceHandle_, gpuHandles_.tileTransferBuffer, batchToUpload,
                                                   candidateUploads)) {
            for (std::size_t index = 0U; index < batchToUpload.size(); ++index) {
                installResidentTile(batchToUpload[index], candidateUploads[index].sliceIndex);
            }
            stagedTileUploads_ = std::move(candidateUploads);
        } else {
            for (auto iterator = batchToUpload.rbegin(); iterator != batchToUpload.rend(); ++iterator) {
                readyToUploadQueue_.push_front(std::move(*iterator));
            }
        }
    }

    allRootTilesResident_ = true;
    for (std::uint8_t cubeFaceIndex = 0U; cubeFaceIndex < globeTileCubeFaceCount; ++cubeFaceIndex) {
        if (!sliceSlots_[cubeFaceIndex].occupied) {
            allRootTilesResident_ = false;
            break;
        }
    }
    stageQuadtreeNodesIfDirty();
    return !stagedTileUploads_.empty() || pendingNodeUploadBytes_ > 0U;
}

void GlobeTileAtlas::uploadReadyTiles(SDL_GPUCopyPass* copyPass) noexcept {
    recordGlobeTileAtlasCopyPass(copyPass, gpuHandles_, stagedTileUploads_, pendingNodeUploadBytes_);
    stagedTileUploads_.clear();
    pendingNodeUploadBytes_ = 0U;
}

void GlobeTileAtlas::bindSamplers(SDL_GPURenderPass* renderPass) const noexcept {
    const SDL_GPUTextureSamplerBinding bindings[2]{
        {gpuHandles_.albedoAtlasTexture, gpuHandles_.linearClampSampler},
        {gpuHandles_.elevationThermalAtlasTexture, gpuHandles_.linearClampSampler},
    };
    SDL_BindGPUFragmentSamplers(renderPass, 3U, bindings, 2U);
}

bool GlobeTileAtlas::hasPendingTiles() const noexcept {
    return activeAtlasAvailable_ &&
           (!readyToUploadQueue_.empty() || (bakeWorker_ != nullptr && bakeWorker_->hasPendingWork()));
}

void GlobeTileAtlas::waitForPendingTiles() noexcept {
    if (bakeWorker_ != nullptr) {
        bakeWorker_->waitForIdle();
    }
}

} // namespace derivean::render::world
