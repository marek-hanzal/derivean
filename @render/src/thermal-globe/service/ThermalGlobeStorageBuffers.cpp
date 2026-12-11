#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"
#include "thermal-globe/fn/ResizableStorageBufferOperations.hpp"
#include "thermal-globe/schema/GlobeDelaunayTriangleRecord.hpp"
#include "thermal-globe/schema/GlobeHierarchyNodeRecord.hpp"
#include "thermal-globe/schema/GlobeVoronoiCellRecord.hpp"

namespace derivean::render::world {

ThermalGlobeStorageBuffers::~ThermalGlobeStorageBuffers() {
    release();
}

void ThermalGlobeStorageBuffers::release() noexcept {
    if (graphicsDeviceHandle_ != nullptr) {
        for (ResizableStorageBuffer* slot : {&cellVisuals_, &hierarchyNodes_, &delaunayTriangles_, &cellTopology_}) {
            releaseResizableStorageBuffer(graphicsDeviceHandle_, *slot);
        }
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
    const glm::vec4 fallbackVisual{};

    struct InitialSlotUpload {
        ResizableStorageBuffer* slot;
        const void* data;
        std::uint32_t byteCount;
    };

    const InitialSlotUpload initialUploads[4] = {
        {&cellTopology_, &fallbackCell, sizeof(fallbackCell)},
        {&delaunayTriangles_, &fallbackTriangle, sizeof(fallbackTriangle)},
        {&hierarchyNodes_, &fallbackNode, sizeof(fallbackNode)},
        {&cellVisuals_, &fallbackVisual, sizeof(fallbackVisual)},
    };
    for (const auto& entry : initialUploads) {
        bool reallocated = false;
        if (!stageResizableStorageBufferUpload(graphicsDeviceHandle_, *entry.slot, entry.data, entry.byteCount, false,
                                               reallocated)) {
            release();
            return false;
        }
    }

    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDeviceHandle_);
    auto* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        release();
        return false;
    }
    for (const auto& entry : initialUploads) {
        recordResizableStorageBufferCopy(copyPass, *entry.slot, entry.byteCount, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
        release();
        return false;
    }
    return true;
}

bool ThermalGlobeStorageBuffers::prepareForMap(SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfaceMap* regionalMap,
                                               engine::camera::OrbitalDiagnosticOverlayMode mapMode) {
    if (graphicsDeviceHandle_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    pendingGrid_.reset();
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
    if (regionalMap == nullptr || regionalMap->grid == nullptr || regionalMap->grid->totalCellCount == 0U) {
        return true;
    }

    const auto* layer = selectPlanetSurfaceMapLayer(*regionalMap, mapMode);
    if (mapMode != engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface && layer == nullptr) {
        return SDL_SetError("The selected globe layer must provide one value and color per cell");
    }
    const bool topologyChanged = uploadedGrid_ != regionalMap->grid;
    const bool visualsChanged = topologyChanged || !hasUploadedVisuals_ || regionalMap->visualRevision == 0U ||
                                regionalMap->visualRevision != uploadedVisualRevision_ || mapMode != uploadedMapMode_;
    if (!topologyChanged && !visualsChanged) {
        return true;
    }

    const auto stageTrackedUpload = [&](ResizableStorageBuffer& slot, const void* data, std::uint32_t bytes,
                                        bool invalidateGrid) {
        bool slotReallocated = false;
        const bool staged =
            stageResizableStorageBufferUpload(graphicsDeviceHandle_, slot, data, bytes, true, slotReallocated);
        if (slotReallocated) {
            if (invalidateGrid) {
                uploadedGrid_.reset();
            }
            hasUploadedVisuals_ = false;
        }
        return staged;
    };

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
        triangleBytes =
            static_cast<std::uint32_t>(packedTopology.triangles.size() * sizeof(GlobeDelaunayTriangleRecord));
        hierarchyBytes =
            static_cast<std::uint32_t>(packedTopology.hierarchyNodes.size() * sizeof(GlobeHierarchyNodeRecord));
        if (!stageTrackedUpload(cellTopology_, packedTopology.cells.data(), cellTopologyBytes, true) ||
            !stageTrackedUpload(delaunayTriangles_, packedTopology.triangles.data(), triangleBytes, true) ||
            !stageTrackedUpload(hierarchyNodes_, packedTopology.hierarchyNodes.data(), hierarchyBytes, true)) {
            return false;
        }
    }

    static_assert(sizeof(glm::vec4) == 16U);
    const auto colorBytes = layer ? static_cast<std::uint32_t>(layer->colors.size() * sizeof(glm::vec4)) : 0U;
    if (layer && !stageTrackedUpload(cellVisuals_, layer->colors.data(), colorBytes, false)) {
        return false;
    }

    auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    if (topologyChanged) {
        recordResizableStorageBufferCopy(copyPass, cellTopology_, cellTopologyBytes, true);
        recordResizableStorageBufferCopy(copyPass, delaunayTriangles_, triangleBytes, true);
        recordResizableStorageBufferCopy(copyPass, hierarchyNodes_, hierarchyBytes, true);
    }
    if (layer) {
        recordResizableStorageBufferCopy(copyPass, cellVisuals_, colorBytes, true);
    }
    SDL_EndGPUCopyPass(copyPass);

    if (topologyChanged) {
        pendingGrid_ = regionalMap->grid;
        pendingRootHierarchyNodeIndices_ = packedTopology.rootHierarchyNodeIndices;
        hasPendingTopologyUpload_ = true;
    }
    pendingVisualRevision_ = regionalMap->visualRevision;
    pendingMapMode_ = mapMode;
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
        hasUploadedVisuals_ = true;
    }
    pendingGrid_.reset();
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
}

void ThermalGlobeStorageBuffers::bind(SDL_GPURenderPass* renderPass) const noexcept {
    SDL_GPUBuffer* const buffers[4] = {
        cellTopology_.buffer,
        delaunayTriangles_.buffer,
        hierarchyNodes_.buffer,
        cellVisuals_.buffer,
    };
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, buffers, 4U);
}

} // namespace derivean::render::world
