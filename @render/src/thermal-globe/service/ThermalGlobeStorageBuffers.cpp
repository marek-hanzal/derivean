// 275 lines. Cohesive RAII lifecycle, staging, deferred submission commit, and binding owner for the five globe fragment storage buffers.
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"
#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"
#include "thermal-globe/schema/GlobeDelaunayTriangleRecord.hpp"
#include "thermal-globe/schema/GlobeHierarchyNodeRecord.hpp"
#include "thermal-globe/schema/GlobeVoronoiCellRecord.hpp"

#include <algorithm>
#include <bit>
#include <cstring>

namespace derivean::render::world {

ThermalGlobeStorageBuffers::~ThermalGlobeStorageBuffers() {
    release();
}

void ThermalGlobeStorageBuffers::releaseSlot(ResizableStorageBuffer& slot) noexcept {
    if (slot.transfer != nullptr) { SDL_ReleaseGPUTransferBuffer(graphicsDeviceHandle_, slot.transfer); slot.transfer = nullptr; }
    if (slot.buffer != nullptr) { SDL_ReleaseGPUBuffer(graphicsDeviceHandle_, slot.buffer); slot.buffer = nullptr; }
    slot.capacityBytes = 0U;
}

void ThermalGlobeStorageBuffers::release() noexcept {
    if (graphicsDeviceHandle_ != nullptr) {
        releaseSlot(edgeOverlays_);
        releaseSlot(cellVisuals_);
        releaseSlot(hierarchyNodes_);
        releaseSlot(delaunayTriangles_);
        releaseSlot(cellTopology_);
        graphicsDeviceHandle_ = nullptr;
    }
    uploadedGrid_.reset();
    pendingGrid_.reset();
    rootHierarchyNodeIndices_ = {};
    pendingRootHierarchyNodeIndices_ = {};
    uploadedVisualRevision_ = 0U;
    hasUploadedVisuals_ = false;
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
}

bool ThermalGlobeStorageBuffers::ensureBufferCapacity(
    ResizableStorageBuffer& slot,
    std::uint32_t requiredBytes,
    bool& reallocatedOut
) {
    reallocatedOut = false;
    const std::uint32_t minimumBytes = std::max(requiredBytes, 16U);
    if (slot.buffer != nullptr && slot.transfer != nullptr && slot.capacityBytes >= minimumBytes) {
        return true;
    }
    const std::uint32_t allocatedBytes = std::bit_ceil(minimumBytes);
    const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, allocatedBytes, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, allocatedBytes, 0U};
    auto* newBuffer = SDL_CreateGPUBuffer(graphicsDeviceHandle_, &storageInformation);
    if (newBuffer == nullptr) return false;
    auto* newTransfer = SDL_CreateGPUTransferBuffer(graphicsDeviceHandle_, &transferInformation);
    if (newTransfer == nullptr) {
        SDL_ReleaseGPUBuffer(graphicsDeviceHandle_, newBuffer);
        return false;
    }
    releaseSlot(slot);
    slot.buffer = newBuffer;
    slot.transfer = newTransfer;
    slot.capacityBytes = allocatedBytes;
    reallocatedOut = true;
    return true;
}

bool ThermalGlobeStorageBuffers::stageUploadBytes(
    ResizableStorageBuffer& slot,
    const void* sourceData,
    std::uint32_t byteCount,
    bool cycleTransfer,
    bool& reallocatedOut
) {
    if (!ensureBufferCapacity(slot, byteCount, reallocatedOut)) return false;
    void* mappedMemory = SDL_MapGPUTransferBuffer(graphicsDeviceHandle_, slot.transfer, cycleTransfer);
    if (mappedMemory == nullptr) return false;
    std::memcpy(mappedMemory, sourceData, byteCount);
    SDL_UnmapGPUTransferBuffer(graphicsDeviceHandle_, slot.transfer);
    return true;
}

bool ThermalGlobeStorageBuffers::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (graphicsDeviceHandle_ != nullptr) {
        return SDL_SetError("Thermal globe storage buffers are already initialized");
    }
    graphicsDeviceHandle_ = graphicsDevice.deviceHandle();
    if (graphicsDeviceHandle_ == nullptr) {
        return SDL_SetError("Thermal globe storage buffers require a graphics device");
    }

    const GlobeVoronoiCellRecord fallbackCell{};
    const GlobeDelaunayTriangleRecord fallbackTriangle{};
    const GlobeHierarchyNodeRecord fallbackNode{};
    const GlobeCellVisualRecord fallbackVisual{};
    const GlobeEdgeOverlayRecord fallbackEdge{};
    bool reallocated = false;

    if (!stageUploadBytes(cellTopology_, &fallbackCell, sizeof(fallbackCell), false, reallocated) ||
        !stageUploadBytes(delaunayTriangles_, &fallbackTriangle, sizeof(fallbackTriangle), false, reallocated) ||
        !stageUploadBytes(hierarchyNodes_, &fallbackNode, sizeof(fallbackNode), false, reallocated) ||
        !stageUploadBytes(cellVisuals_, &fallbackVisual, sizeof(fallbackVisual), false, reallocated) ||
        !stageUploadBytes(edgeOverlays_, &fallbackEdge, sizeof(fallbackEdge), false, reallocated)) {
        release();
        return false;
    }

    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDeviceHandle_);
    auto* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) SDL_CancelGPUCommandBuffer(commandBuffer);
        release();
        return false;
    }
    const auto copyFallback = [&](const ResizableStorageBuffer& slot, std::uint32_t byteCount) {
        const SDL_GPUTransferBufferLocation source{slot.transfer, 0U};
        const SDL_GPUBufferRegion destination{slot.buffer, 0U, byteCount};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
    };
    copyFallback(cellTopology_, sizeof(fallbackCell));
    copyFallback(delaunayTriangles_, sizeof(fallbackTriangle));
    copyFallback(hierarchyNodes_, sizeof(fallbackNode));
    copyFallback(cellVisuals_, sizeof(fallbackVisual));
    copyFallback(edgeOverlays_, sizeof(fallbackEdge));
    SDL_EndGPUCopyPass(copyPass);
    if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
        release();
        return false;
    }
    return true;
}

bool ThermalGlobeStorageBuffers::prepareForMap(
    SDL_GPUCommandBuffer* commandBuffer,
    const PlanetSurfaceMap* regionalMap,
    engine::camera::OrbitalDiagnosticOverlayMode mapMode,
    bool showVectorOverlay,
    bool showEdgeOverlay
) {
    if (graphicsDeviceHandle_ == nullptr || commandBuffer == nullptr) return false;
    pendingGrid_.reset();
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
    if (regionalMap == nullptr || regionalMap->grid == nullptr || regionalMap->grid->totalCellCount == 0U) {
        return true;
    }

    const bool topologyChanged = uploadedGrid_ != regionalMap->grid;
    const bool visualsChanged = topologyChanged || !hasUploadedVisuals_ ||
        regionalMap->visualRevision == 0U ||
        regionalMap->visualRevision != uploadedVisualRevision_ ||
        mapMode != uploadedMapMode_ ||
        showVectorOverlay != uploadedVectorOverlay_ ||
        showEdgeOverlay != uploadedEdgeOverlay_;
    if (!topologyChanged && !visualsChanged) {
        return true;
    }

    PackedGlobeVoronoiTopology packedTopology{};
    std::uint32_t cellTopologyBytes = 0U;
    std::uint32_t triangleBytes = 0U;
    std::uint32_t hierarchyBytes = 0U;
    if (topologyChanged) {
        packedTopology = packGlobeVoronoiTopology(*regionalMap->grid);
        if (packedTopology.cells.empty() || packedTopology.triangles.empty() || packedTopology.hierarchyNodes.empty()) {
            return false;
        }
        cellTopologyBytes = static_cast<std::uint32_t>(packedTopology.cells.size() * sizeof(GlobeVoronoiCellRecord));
        triangleBytes = static_cast<std::uint32_t>(packedTopology.triangles.size() * sizeof(GlobeDelaunayTriangleRecord));
        hierarchyBytes = static_cast<std::uint32_t>(packedTopology.hierarchyNodes.size() * sizeof(GlobeHierarchyNodeRecord));
        bool topologyReallocated = false;
        const auto stageTopology = [&](ResizableStorageBuffer& slot, const void* data, std::uint32_t bytes) {
            bool slotReallocated = false;
            const bool staged = stageUploadBytes(slot, data, bytes, true, slotReallocated);
            topologyReallocated = topologyReallocated || slotReallocated;
            return staged;
        };
        const bool topologyStaged =
            stageTopology(cellTopology_, packedTopology.cells.data(), cellTopologyBytes) &&
            stageTopology(delaunayTriangles_, packedTopology.triangles.data(), triangleBytes) &&
            stageTopology(hierarchyNodes_, packedTopology.hierarchyNodes.data(), hierarchyBytes);
        if (topologyReallocated) {
            uploadedGrid_.reset();
            hasUploadedVisuals_ = false;
        }
        if (!topologyStaged) return false;
    }

    packGlobeCellVisualRecords(*regionalMap, mapMode, showVectorOverlay, scratchCellVisuals_);
    const std::uint32_t cellVisualBytes =
        static_cast<std::uint32_t>(scratchCellVisuals_.size() * sizeof(GlobeCellVisualRecord));
    bool visualReallocated = false;
    if (!stageUploadBytes(cellVisuals_, scratchCellVisuals_.data(), cellVisualBytes, true, visualReallocated)) {
        if (visualReallocated) hasUploadedVisuals_ = false;
        return false;
    }
    if (visualReallocated) hasUploadedVisuals_ = false;

    std::uint32_t edgeOverlayBytes = 0U;
    if (showEdgeOverlay) {
        packGlobeEdgeOverlayRecords(*regionalMap, scratchEdgeOverlays_);
        if (!scratchEdgeOverlays_.empty()) {
            edgeOverlayBytes = static_cast<std::uint32_t>(scratchEdgeOverlays_.size() * sizeof(GlobeEdgeOverlayRecord));
            bool edgeReallocated = false;
            if (!stageUploadBytes(edgeOverlays_, scratchEdgeOverlays_.data(), edgeOverlayBytes, true, edgeReallocated)) {
                if (edgeReallocated) hasUploadedVisuals_ = false;
                return false;
            }
            if (edgeReallocated) hasUploadedVisuals_ = false;
        }
    }

    auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) return false;
    const auto uploadSlot = [&](const ResizableStorageBuffer& slot, std::uint32_t byteCount) {
        const SDL_GPUTransferBufferLocation source{slot.transfer, 0U};
        const SDL_GPUBufferRegion destination{slot.buffer, 0U, byteCount};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, true);
    };
    if (topologyChanged) {
        uploadSlot(cellTopology_, cellTopologyBytes);
        uploadSlot(delaunayTriangles_, triangleBytes);
        uploadSlot(hierarchyNodes_, hierarchyBytes);
    }
    uploadSlot(cellVisuals_, cellVisualBytes);
    if (edgeOverlayBytes > 0U) uploadSlot(edgeOverlays_, edgeOverlayBytes);
    SDL_EndGPUCopyPass(copyPass);

    if (topologyChanged) {
        pendingGrid_ = regionalMap->grid;
        pendingRootHierarchyNodeIndices_ = packedTopology.rootHierarchyNodeIndices;
        hasPendingTopologyUpload_ = true;
    }
    pendingVisualRevision_ = regionalMap->visualRevision;
    pendingMapMode_ = mapMode;
    pendingVectorOverlay_ = showVectorOverlay;
    pendingEdgeOverlay_ = showEdgeOverlay;
    hasPendingUpload_ = true;
    return true;
}

void ThermalGlobeStorageBuffers::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingUpload_) {
        if (hasPendingTopologyUpload_) {
            uploadedGrid_ = std::move(pendingGrid_);
            rootHierarchyNodeIndices_ = pendingRootHierarchyNodeIndices_;
        }
        uploadedVisualRevision_ = pendingVisualRevision_;
        uploadedMapMode_ = pendingMapMode_;
        uploadedVectorOverlay_ = pendingVectorOverlay_;
        uploadedEdgeOverlay_ = pendingEdgeOverlay_;
        hasUploadedVisuals_ = true;
    }
    pendingGrid_.reset();
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
}

void ThermalGlobeStorageBuffers::bind(SDL_GPURenderPass* renderPass) const noexcept {
    SDL_GPUBuffer* const buffers[5] = {
        cellTopology_.buffer,
        delaunayTriangles_.buffer,
        hierarchyNodes_.buffer,
        cellVisuals_.buffer,
        edgeOverlays_.buffer,
    };
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, buffers, 5U);
}

} // namespace derivean::render::world
