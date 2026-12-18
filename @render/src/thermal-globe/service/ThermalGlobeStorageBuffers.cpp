#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"
#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"
#include "thermal-globe/fn/ResizableStorageBufferOperations.hpp"
#include "thermal-globe/schema/GlobeDelaunayTriangleRecord.hpp"
#include "thermal-globe/schema/GlobeHierarchyNodeRecord.hpp"
#include "thermal-globe/schema/GlobeVoronoiCellRecord.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <utility>

namespace derivean::render::world {

ThermalGlobeStorageBuffers::~ThermalGlobeStorageBuffers() {
    release();
}

void ThermalGlobeStorageBuffers::release() noexcept {
    if (graphicsDeviceHandle_ != nullptr) {
        for (ResizableStorageBuffer* slot :
             {&edgeOverlays_, &cellVisuals_, &hierarchyNodes_, &delaunayTriangles_, &cellTopology_}) {
            releaseResizableStorageBuffer(graphicsDeviceHandle_, *slot);
        }
        graphicsDeviceHandle_ = nullptr;
    }
    uploadedGrid_.reset();
    pendingGrid_.reset();
    rootHierarchyNodeIndices_ = {};
    pendingRootHierarchyNodeIndices_ = {};
    uploadedVisualRevision_ = 0U;
    uploadedBuildSerial_ = 0U;
    hasUploadedVisuals_ = false;
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
    exposureAdaptationState_ = {};
    hasExposureTimestamp_ = false;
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

    struct InitialSlotUpload {
        ResizableStorageBuffer* slot;
        const void* data;
        std::uint32_t byteCount;
    };

    const InitialSlotUpload initialUploads[5] = {
        {&cellTopology_, &fallbackCell, sizeof(fallbackCell)},
        {&delaunayTriangles_, &fallbackTriangle, sizeof(fallbackTriangle)},
        {&hierarchyNodes_, &fallbackNode, sizeof(fallbackNode)},
        {&cellVisuals_, &fallbackVisual, sizeof(fallbackVisual)},
        {&edgeOverlays_, &fallbackEdge, sizeof(fallbackEdge)},
    };
    for (const auto& entry : initialUploads) {
        bool reallocated = false;
        if (!stageResizableStorageBufferUpload(graphicsDeviceHandle_, *entry.slot, entry.data, entry.byteCount, false,
                                               reallocated)) {
            release();
            return false;
        }
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDeviceHandle_);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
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
                                               engine::camera::OrbitalDiagnosticOverlayMode mapMode,
                                               engine::camera::VectorOverlayMode vectorOverlayMode,
                                               bool showEdgeOverlay) {
    if (graphicsDeviceHandle_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    pendingGrid_.reset();
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
    if (regionalMap == nullptr || regionalMap->grid == nullptr || regionalMap->grid->totalCellCount == 0U) {
        return true;
    }

    const bool topologyChanged = uploadedGrid_ != regionalMap->grid;
    const bool visualsChanged = topologyChanged || !hasUploadedVisuals_ || regionalMap->visualRevision == 0U ||
                                regionalMap->visualRevision != uploadedVisualRevision_ ||
                                regionalMap->buildSerial == 0U || regionalMap->buildSerial != uploadedBuildSerial_ ||
                                mapMode != uploadedMapMode_ || vectorOverlayMode != uploadedVectorOverlayMode_ ||
                                showEdgeOverlay != uploadedEdgeOverlay_;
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

    std::shared_ptr<const PackedGlobeVoronoiTopology> packedTopology;
    std::uint32_t cellTopologyBytes = 0U;
    std::uint32_t triangleBytes = 0U;
    std::uint32_t hierarchyBytes = 0U;
    if (topologyChanged) {
        packedTopology = regionalMap->packedTopology ? regionalMap->packedTopology
                                                     : acquirePackedGlobeVoronoiTopology(regionalMap->grid);
        if (!packedTopology || packedTopology->cells.empty() || packedTopology->triangles.empty() ||
            packedTopology->hierarchyNodes.empty()) {
            return false;
        }
        cellTopologyBytes = static_cast<std::uint32_t>(packedTopology->cells.size() * sizeof(GlobeVoronoiCellRecord));
        triangleBytes =
            static_cast<std::uint32_t>(packedTopology->triangles.size() * sizeof(GlobeDelaunayTriangleRecord));
        hierarchyBytes =
            static_cast<std::uint32_t>(packedTopology->hierarchyNodes.size() * sizeof(GlobeHierarchyNodeRecord));
        if (!stageTrackedUpload(cellTopology_, packedTopology->cells.data(), cellTopologyBytes, true) ||
            !stageTrackedUpload(delaunayTriangles_, packedTopology->triangles.data(), triangleBytes, true) ||
            !stageTrackedUpload(hierarchyNodes_, packedTopology->hierarchyNodes.data(), hierarchyBytes, true)) {
            return false;
        }
    }

    packGlobeVisualRecords(*regionalMap, mapMode, vectorOverlayMode, showEdgeOverlay, scratchCellVisuals_,
                           scratchEdgeOverlays_);
    const std::uint32_t cellVisualBytes =
        static_cast<std::uint32_t>(scratchCellVisuals_.size() * sizeof(GlobeCellVisualRecord));
    const std::uint32_t edgeOverlayBytes =
        static_cast<std::uint32_t>(scratchEdgeOverlays_.size() * sizeof(GlobeEdgeOverlayRecord));
    if (!stageTrackedUpload(cellVisuals_, scratchCellVisuals_.data(), cellVisualBytes, false) ||
        !stageTrackedUpload(edgeOverlays_, scratchEdgeOverlays_.data(), edgeOverlayBytes, false)) {
        return false;
    }

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    if (topologyChanged) {
        recordResizableStorageBufferCopy(copyPass, cellTopology_, cellTopologyBytes, true);
        recordResizableStorageBufferCopy(copyPass, delaunayTriangles_, triangleBytes, true);
        recordResizableStorageBufferCopy(copyPass, hierarchyNodes_, hierarchyBytes, true);
    }
    recordResizableStorageBufferCopy(copyPass, cellVisuals_, cellVisualBytes, true);
    recordResizableStorageBufferCopy(copyPass, edgeOverlays_, edgeOverlayBytes, true);
    SDL_EndGPUCopyPass(copyPass);

    if (topologyChanged) {
        pendingGrid_ = regionalMap->grid;
        pendingRootHierarchyNodeIndices_ = packedTopology->rootHierarchyNodeIndices;
        hasPendingTopologyUpload_ = true;
    }
    pendingVisualRevision_ = regionalMap->visualRevision;
    pendingBuildSerial_ = regionalMap->buildSerial;
    pendingMapMode_ = mapMode;
    pendingVectorOverlayMode_ = vectorOverlayMode;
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
        uploadedBuildSerial_ = pendingBuildSerial_;
        uploadedMapMode_ = pendingMapMode_;
        uploadedVectorOverlayMode_ = pendingVectorOverlayMode_;
        uploadedEdgeOverlay_ = pendingEdgeOverlay_;
        hasUploadedVisuals_ = true;
    }
    pendingGrid_.reset();
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
}

void ThermalGlobeStorageBuffers::bind(SDL_GPURenderPass* renderPass) const noexcept {
    SDL_GPUBuffer* const buffers[5] = {
        cellTopology_.buffer, delaunayTriangles_.buffer, hierarchyNodes_.buffer,
        cellVisuals_.buffer,  edgeOverlays_.buffer,
    };
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, buffers, 5U);
}

float ThermalGlobeStorageBuffers::resolveAdaptedOrbitalExposure(float targetExposureScale, std::uint64_t mapIdentity,
                                                                std::uint64_t visualRevision, bool flatMapEnabled,
                                                                bool daylightEnabled,
                                                                bool diagnosticOverlayActive) noexcept {
    constexpr double orbitalExposureTimeConstantSeconds = 0.28;
    const auto now = std::chrono::steady_clock::now();
    const bool modeSwitched = !hasExposureTimestamp_ || lastExposureFlatMapEnabled_ != flatMapEnabled ||
                              lastExposureDiagnosticOverlayActive_ != diagnosticOverlayActive;
    const double frameDeltaSeconds =
        modeSwitched ? 0.0 : std::chrono::duration<double>(now - lastExposureFrameTimestamp_).count();
    lastExposureFrameTimestamp_ = now;
    hasExposureTimestamp_ = true;
    lastExposureFlatMapEnabled_ = flatMapEnabled;
    lastExposureDiagnosticOverlayActive_ = diagnosticOverlayActive;
    return advanceAdaptedCameraExposureScale(exposureAdaptationState_, targetExposureScale, frameDeltaSeconds,
                                             mapIdentity, visualRevision, glm::dvec3{0.0}, daylightEnabled,
                                             orbitalExposureTimeConstantSeconds);
}

} // namespace derivean::render::world
